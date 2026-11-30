#!/usr/bin/env python3
import os
import sys
from os import path
from rnannot.parser import parse_args
from sys import argv, exit
from rnannot.utils import (get_trimmomatic_jar_path, get_fastqc_path, get_trimmomatic_adapter_path,
                           get_hisat2_command_path, get_bbmap_command_path, get_bbmap_adapter_path,
                           get_picard_jar_path, get_bam_to_bigwig_path, get_regtools_path)
try:
    from rnannot.utils import get_isoseq_primer_path
except ImportError:                       # utils.py not updated yet: no bundled primer lookup
    def get_isoseq_primer_path(name):
        return None
import subprocess
from zipfile import ZipFile
import gzip
import shutil
from itertools import islice, chain
import urllib.request
import urllib.parse
import urllib.error
import datetime
import random
import glob
import re

FASTQ_EXTS = ('.fastq.gz', '.fq.gz', '.fastq', '.fq')
# sample name, then _R1/_R2, _1/_2, .R1/.R2 or .1/.2, optionally followed by Illumina's _001
PAIR_RE = re.compile(r'^(?P<sample>.+?)[._]R?(?P<read>[12])(?:_001)?$', re.IGNORECASE)
# Rank words skipped when parsing scientific names (same rules as i5k_naming.py)
RANK_MARKERS = {'subsp.', 'subsp', 'ssp.', 'ssp', 'var.', 'var', 'subvar.',
                'f.', 'forma', 'cf.', 'aff.', 'x', '×'}
# Environment variables that identify a Slurm job and its memory allocation
SLURM_KEYS = ('SLURM_JOB_ID', 'SLURM_JOBID', 'SLURM_MEM_PER_NODE', 'SLURM_MEM_PER_CPU')

# Long-read (PacBio Iso-Seq) support
LONG_READ_PLATFORMS = {'PACBIO_SMRT'}
UNSUPPORTED_PLATFORMS = {'ABI_SOLID', 'OXFORD_NANOPORE'}
LONG_READ_EXTS = ('.fastq.gz', '.fq.gz', '.fastq', '.fq',
                  '.fasta.gz', '.fa.gz', '.fasta', '.fa', '.bam')
ISOSEQ_STAGES = ('auto', 'subreads', 'hifi', 'sreads', 'fl', 'flnc', 'clustered')
RNASEQ_LABEL = 'RNA-Seq-alignments'
ISOSEQ_LABEL = 'Iso-seq-alignments'
# intermediates created inside a run folder (never the user's original files)
LONG_READ_TEMP = ('*.reads.fastq', '*.ccs.bam', '*.fl.*', '*.flnc.*',
                  '*.sorted.bam', '*.aligned.bam')


def is_long_read(platform):
    return (platform or '').upper() in LONG_READ_PLATFORMS


# ---------------------------------------------------------------------------
# Naming
# ---------------------------------------------------------------------------
def normalize_scientific_name(name):
    """Underscores and any run of whitespace become single spaces.
    e.g. 'Osmia lignaria_lignaria' -> 'Osmia lignaria lignaria'. Scientific names never
    contain underscores, so this is safe.
    """
    return ' '.join(name.replace('_', ' ').split())


def parse_scientific_name(scientific_name):
    """Return [genus, species] or [genus, species, subspecies], cleaned for file names."""
    name = normalize_scientific_name(scientific_name)
    parts = [p for p in name.split() if p.lower() not in RANK_MARKERS]
    parts = [re.sub(r'[^A-Za-z0-9]', '', p) for p in parts]
    parts = [p for p in parts if p]
    if len(parts) < 2:
        raise ValueError('Cannot parse genus and species from "{}"'.format(scientific_name))
    if len(parts) > 3:
        parts = parts[:2] + [parts[-1]]   # keep the lowest infraspecific epithet
    return parts


def make_name_prefix(scientific_name):
    """Genus_species[_subspecies] from a scientific name, safe for filenames."""
    return '_'.join(parse_scientific_name(scientific_name))


def _clean_name(name):
    """Reduce a name to letters, digits and underscores (same rule as --prefix)."""
    name = re.sub(r'[^A-Za-z0-9_]+', '_', name)
    return re.sub(r'_+', '_', name).strip('_')


def make_input_name_prefix(sample_names):
    """Common leading tokens of the sample names.
    e.g. Zacosmia_maculata_Head, Zacosmia_maculata_Thorax -> Zacosmia_maculata.
    Names are split on '_', '.' and '-' so the prefix always ends on a whole token.
    A single sample gives its whole name.
    """
    names = sorted(set(sample_names))
    if len(names) == 1:
        prefix = names[0]
    else:
        common = []
        for parts in zip(*(re.split(r'[._-]', n) for n in names)):
            if len(set(parts)) != 1:
                break
            common.append(parts[0])
        prefix = '_'.join(common)
    prefix = _clean_name(prefix)
    if not prefix:
        raise ValueError('input sample names have no common prefix: {}'.format(', '.join(names)))
    return prefix


def make_tsv_name_prefix(tsv_path):
    """Input TSV file name without its extension(s), e.g. Apis_runs.tsv.gz -> Apis_runs."""
    name = path.basename(tsv_path)
    for ext in ('.gz', '.tsv', '.txt', '.csv'):
        if name.lower().endswith(ext):
            name = name[:-len(ext)]
    prefix = _clean_name(name)
    if not prefix:
        raise ValueError('cannot derive a prefix from the file name "{}"'.format(path.basename(tsv_path)))
    return prefix


def sample_label(sample, strip_prefixes):
    """Sample name without a leading species/prefix part, e.g. Zacosmia_maculata_Head -> Head."""
    s = _clean_name(sample)
    for p in strip_prefixes:
        if p and s == p:
            return ''
        if p and s.startswith(p + '_'):
            return s[len(p) + 1:]
    return s


# ---------------------------------------------------------------------------
# Resources (threads / memory)
# ---------------------------------------------------------------------------
def resolve_threads(requested):
    """Return the thread count as a string, based on the CPUs this job may use.
    os.sched_getaffinity reflects the Slurm allocation (inherited inside
    Apptainer); os.cpu_count would report every CPU on the node.
    """
    try:
        available = len(os.sched_getaffinity(0))
    except AttributeError:  # non-Linux fallback
        available = os.cpu_count() or 1
    if requested is None or str(requested).strip().lower() in ('', '0', 'auto'):
        return str(available)
    n = int(requested)
    if n > available:
        print('Requested {} threads but only {} CPUs are available; using {}'.format(
            n, available, available))
        n = available
    return str(max(n, 1))


def _read_proc_environ(pid):
    """Environment of process pid as a dict, or None if it cannot be read."""
    try:
        with open('/proc/{}/environ'.format(pid), 'rb') as f:
            data = f.read()
    except OSError:
        return None
    env = {}
    for item in data.split(b'\0'):
        if b'=' in item:
            key, value = item.split(b'=', 1)
            env[key.decode(errors='replace')] = value.decode(errors='replace')
    return env


def _parent_pid(pid):
    """Parent PID of pid from /proc/<pid>/stat, or 0 if unknown."""
    try:
        with open('/proc/{}/stat'.format(pid)) as f:
            stat = f.read()
        # fields after the ")" that closes the command name: state, ppid, ...
        return int(stat.rsplit(')', 1)[1].split()[1])
    except (OSError, ValueError, IndexError):
        return 0


def _find_slurm_env():
    """Find the Slurm job environment.
    Returns (env, where, unreadable). Under 'apptainer exec --cleanenv' the Slurm
    variables are removed from this process, but the batch shell that started
    Apptainer still has them, so walk up the parent processes and read theirs.
    """
    if any(os.environ.get(k) for k in SLURM_KEYS):
        return dict(os.environ), 'this process', False
    unreadable = False
    pid = os.getppid()
    seen = set()
    while pid > 1 and pid not in seen:
        seen.add(pid)
        env = _read_proc_environ(pid)
        if env is None:
            unreadable = True
        elif any(env.get(k) for k in SLURM_KEYS):
            return env, 'parent process {}'.format(pid), unreadable
        pid = _parent_pid(pid)
    return {}, None, unreadable


def _slurm_mem_gb(env):
    """Memory granted by Slurm in GB, from a job environment dict, or None."""
    try:
        if env.get('SLURM_MEM_PER_NODE'):
            return int(env['SLURM_MEM_PER_NODE']) / 1024
        if env.get('SLURM_MEM_PER_CPU'):
            cpus = (env.get('SLURM_CPUS_ON_NODE') or env.get('SLURM_CPUS_PER_TASK')
                    or len(os.sched_getaffinity(0)))
            return int(env['SLURM_MEM_PER_CPU']) * int(cpus) / 1024
    except (ValueError, TypeError):
        pass
    return None


def _cgroup_mounts():
    """Cgroup mounts visible to this process: {'v2': (mount_point, root), 'memory': (...)}."""
    mounts = {}
    try:
        with open('/proc/self/mountinfo') as f:
            for line in f:
                left, _, right = line.partition(' - ')
                fields = left.split()
                rfields = right.split()
                if len(fields) < 5 or not rfields:
                    continue
                mount_root, mount_point, fstype = fields[3], fields[4], rfields[0]
                if fstype == 'cgroup2':
                    mounts.setdefault('v2', (mount_point, mount_root))
                elif fstype == 'cgroup' and len(rfields) >= 3 and 'memory' in rfields[2].split(','):
                    mounts.setdefault('memory', (mount_point, mount_root))
    except OSError:
        pass
    mounts.setdefault('v2', ('/sys/fs/cgroup', '/'))
    mounts.setdefault('memory', ('/sys/fs/cgroup/memory', '/'))
    return mounts


def _cgroup_limit_bytes():
    """Smallest memory limit on this process's cgroup path (v2 or v1), or None.
    Slurm usually sets the limit on the job cgroup, not the step/task cgroup the
    process lives in, so walk from the process's cgroup up to the mount root.
    """
    try:
        with open('/proc/self/cgroup') as f:
            lines = f.read().splitlines()
    except OSError:
        return None
    mounts = _cgroup_mounts()
    limits = []
    for line in lines:
        parts = line.split(':', 2)
        if len(parts) != 3:
            continue
        hier, controllers, cg_path = parts
        if hier == '0' and controllers == '':                 # cgroup v2
            mount_point, mount_root = mounts['v2']
            fname = 'memory.max'
        elif 'memory' in controllers.split(','):              # cgroup v1
            mount_point, mount_root = mounts['memory']
            fname = 'memory.limit_in_bytes'
        else:
            continue
        rel = cg_path
        if mount_root != '/' and rel.startswith(mount_root):
            rel = rel[len(mount_root):]
        rel = rel.strip('/')
        while True:
            candidate = path.join(mount_point, rel, fname) if rel else path.join(mount_point, fname)
            try:
                with open(candidate) as f:
                    value = f.read().strip()
                if value != 'max' and int(value) < 2**60:     # huge value = no limit
                    limits.append(int(value))
            except (OSError, ValueError):
                pass
            if not rel:
                break
            rel = path.dirname(rel)
    return min(limits) if limits else None


def resolve_mem_gb(requested):
    """Usable memory in GB.
    Detected limits (smallest wins): Slurm allocation from this process or an
    ancestor process, and the cgroup memory limit. -M overrides, capped at the
    detected limit. Physical RAM is used only when not running in a Slurm job.
    """
    phys = os.sysconf('SC_PAGE_SIZE') * os.sysconf('SC_PHYS_PAGES') / 1024**3
    slurm_env, where, unreadable = _find_slurm_env()
    slurm = _slurm_mem_gb(slurm_env) if slurm_env else None
    limit = _cgroup_limit_bytes()
    cgroup = limit / 1024**3 if limit else None
    found = []
    if slurm:
        found.append((slurm, 'Slurm allocation (from {})'.format(where)))
    if cgroup:
        found.append((cgroup, 'cgroup memory limit'))
    if found:
        detected, source = min(found)
    else:
        detected, source = None, None
    if requested is not None and str(requested).strip().lower() not in ('', '0', 'auto'):
        n = float(requested)
        if detected is not None and n > detected:
            print('Requested {} GB but only {:.0f} GB are available ({}); using {:.0f}'.format(
                n, detected, source, detected))
            n = detected
        print('Memory limit source: -M {:.0f} GB'.format(n))
        return n
    if detected is not None:
        print('Memory limit source: {}'.format(source))
        return detected
    if slurm_env or unreadable:
        raise SystemExit(
            'ERROR: could not determine this job\'s memory limit (only the node\'s {:.0f} GB is visible).\n'
            'Pass -M <GB> with the memory requested from Slurm.'.format(phys))
    print('WARNING: not running in a Slurm job; assuming all {:.0f} GB of physical RAM. '
          'Use -M to set the memory available to this run.'.format(phys))
    return phys


def java_xmx(mem_gb, fraction=0.8):
    """-Xmx flag for Java tools: a fraction of the job's memory, leaving JVM/OS headroom."""
    return '-Xmx{}g'.format(max(1, int(mem_gb * fraction)))


def sort_mem_per_thread(mem_gb, threads, fraction=0.5):
    """samtools sort -m value so that all sort threads together use at most fraction of memory."""
    per_thread_mb = int(mem_gb * fraction * 1024 / max(int(threads), 1))
    per_thread_mb = max(100, min(per_thread_mb, 4096))
    return '{}M'.format(per_thread_mb)


# ---------------------------------------------------------------------------
# Local FASTQ input
# ---------------------------------------------------------------------------
def stage_local_fastq(src, dest):
    """Place a local FASTQ at dest: symlink plain files, decompress gzipped ones."""
    if src.endswith('.gz'):
        with gzip.open(src, 'rb') as f_in, open(dest, 'wb') as f_out:
            shutil.copyfileobj(f_in, f_out)
    else:
        os.symlink(src, dest)   # cleanup removes the link, never the original


def discover_local_fastq(fastq_dir):
    """Scan fastq_dir and return [(sample, 'SINGLE'|'PAIRED', fq1, fq2_or_None), ...]."""
    fastq_dir = path.abspath(fastq_dir)
    if not path.isdir(fastq_dir):
        print('FASTQ directory not found: {}'.format(fastq_dir))
        exit(1)
    reads = {}      # sample -> {'1': path, '2': path, 'SE': path}
    errors = []
    for name in sorted(os.listdir(fastq_dir)):
        full = path.join(fastq_dir, name)
        ext = next((e for e in FASTQ_EXTS if name.lower().endswith(e)), None)
        if ext is None or not path.isfile(full):
            continue
        stem = name[:-len(ext)]
        m = PAIR_RE.match(stem)
        sample, read = (m.group('sample'), m.group('read')) if m else (stem, 'SE')
        slot = reads.setdefault(sample, {})
        if read in slot:
            errors.append('{}: more than one file for read {}: {} and {}'.format(
                sample, read, path.basename(slot[read]), name))
        slot[read] = full
    samples = []
    for sample, slot in sorted(reads.items()):
        if 'SE' in slot and ('1' in slot or '2' in slot):
            errors.append('{}: has both single-end and paired files'.format(sample))
        elif '1' in slot and '2' in slot:
            samples.append((sample, 'PAIRED', slot['1'], slot['2']))
        else:
            if '2' in slot:
                print('WARNING: {} has only a read-2 file; processing as single-end'.format(sample))
            only = slot.get('SE') or slot.get('1') or slot.get('2')
            samples.append((sample, 'SINGLE', only, None))
    if not samples:
        errors.append('No FASTQ files found in {}'.format(fastq_dir))
    if errors:
        print('Problems found in the FASTQ directory:')
        for e in errors:
            print('  ' + e)
        exit(1)
    print('Detected {} local sample(s):'.format(len(samples)))
    for sample, layout, fq1, fq2 in samples:
        print('  {:30s} {:7s} {}{}'.format(sample, layout, path.basename(fq1),
                                           ', ' + path.basename(fq2) if fq2 else ''))
    return samples


# ---------------------------------------------------------------------------
# Iso-Seq (PacBio long-read) input
# ---------------------------------------------------------------------------
def discover_local_long_reads(input_dir):
    """Return [(sample, 'SINGLE', file, None), ...]; every file is its own sample."""
    input_dir = path.abspath(input_dir)
    if not path.isdir(input_dir):
        print('Input directory not found: {}'.format(input_dir))
        exit(1)
    samples, seen, errors = [], {}, []
    for name in sorted(os.listdir(input_dir)):
        full = path.join(input_dir, name)
        ext = next((e for e in LONG_READ_EXTS if name.lower().endswith(e)), None)
        if ext is None or not path.isfile(full):
            continue                                  # skips .pbi, .bai, etc.
        sample = name[:-len(ext)]
        if sample in seen:
            errors.append('{}: more than one file ({} and {})'.format(sample, seen[sample], name))
        seen[sample] = name
        samples.append((sample, 'SINGLE', full, None))
    if not samples:
        errors.append('No long-read files found in {}'.format(input_dir))
    if errors:
        print('Problems found in the input directory:')
        for e in errors:
            print('  ' + e)
        exit(1)
    print('Detected {} long-read sample(s):'.format(len(samples)))
    for sample, _, f, _ in samples:
        print('  {:30s} {}'.format(sample, path.basename(f)))
    return samples


def run_logged(cmd, log_prefix):
    with open(log_prefix + '.log', 'w') as f_out, open(log_prefix + '.errlog', 'w') as f_err:
        subprocess.run(cmd, stdout=f_out, stderr=f_err, check=True)


def isoseq_cmd():
    return 'isoseq' if shutil.which('isoseq') else 'isoseq3'   # older installs use isoseq3


def read_bam_header(bam):
    return subprocess.run(['samtools', 'view', '-H', bam],
                          capture_output=True, text=True, check=True).stdout


def count_bam_records(bam, threads):
    out = subprocess.run(['samtools', 'view', '-c', '-@', str(threads), bam],
                         capture_output=True, text=True, check=True).stdout
    return int(out.strip())


def count_fasta_records(fasta):
    with open(fasta) as f:
        return sum(1 for line in f if line.startswith('>'))


def guess_pacbio_read_type(seq_path, n=5000):
    """'subreads' if several reads come from one ZMW, else 'ccs' or 'unknown' (FASTQ or FASTA)."""
    opener = gzip.open if seq_path.endswith('.gz') else open
    ccs = sub = seen = 0
    zmws = set()
    with opener(seq_path, 'rt') as f:
        first = f.readline()
        fasta = first.startswith('>')
        for i, line in enumerate(chain([first], f)):
            if (fasta and not line.startswith('>')) or (not fasta and i % 4):
                continue
            fields = line[1:].split() or ['']
            # fasterq-dump headers can look like '@SRR123.1 m64.../ZMW/ccs length=...'
            name = next((t for t in fields if t.count('/') >= 2), fields[0])
            parts = name.split('/')
            if len(parts) >= 3 and parts[2].startswith('ccs'):
                ccs += 1
            elif len(parts) >= 3 and re.fullmatch(r'\d+_\d+', parts[2]):
                sub += 1
                zmws.add(parts[1])
            seen += 1
            if seen >= n:
                break
    if sub and sub > len(zmws) * 1.5:     # several reads per ZMW
        return 'subreads'
    return 'ccs' if ccs else 'unknown'


def lima_clipped_isoseq_primers(header):
    """True only if a lima run in Iso-Seq mode actually clipped primers."""
    for line in header.splitlines():
        if line.startswith('@PG') and '\tID:lima' in line:
            cl = line.split('CL:', 1)[-1]
            if '--isoseq' in cl and '--no-clip' not in cl:
                return True
    return False


def detect_isoseq_stage(src):
    """Guess the PacBio processing stage from the BAM header, falling back to the file name."""
    name = path.basename(src).lower()
    if '.fltnc.' in name:
        return 'single_cell'
    if '.flnc.' in name:
        return 'flnc'
    if not name.endswith('.bam'):
        if 'clustered' in name:
            return 'clustered'
        return 'subreads' if guess_pacbio_read_type(src) == 'subreads' else 'unknown'
    header = read_bam_header(src)
    pg = '\n'.join(l for l in header.splitlines() if l.startswith('@PG'))
    rg = '\n'.join(l for l in header.splitlines() if l.startswith('@RG'))
    if re.search(r'isoseq3? (tag|correct|groupdedup)', pg):
        return 'single_cell'
    if re.search(r'isoseq3? cluster', pg) or 'clustered' in name:
        return 'clustered'
    if re.search(r'isoseq3? refine', pg):
        return 'flnc'
    if lima_clipped_isoseq_primers(header):
        return 'fl'
    if 'READTYPE=SEGMENT' in rg or '\tID:skera' in pg:
        return 'sreads'
    if 'READTYPE=SUBREAD' in rg:
        return 'subreads'
    if 'READTYPE=CCS' in rg or re.search(r'\tID:ccs\b', pg):
        return 'hifi'
    return 'unknown'


def resolve_primers(user_primers, src):
    """User file first; otherwise a bundled set named in the BAM's @RG BarcodeFile field."""
    if user_primers:
        return user_primers
    if src.endswith('.bam'):
        m = re.search(r'BarcodeFile=([^;\t\n]+)', read_bam_header(src))
        if m:
            bundled = get_isoseq_primer_path(path.basename(m.group(1)))
            if bundled:
                print('Using bundled primer set {} (from BAM header)'.format(path.basename(bundled)))
                return bundled
    return None


def prepare_isoseq_reads(src, stage, primers, work_dir, run, threads, require_polya):
    """Bring input to FLNC where possible.
    Returns [(label, reads_path, oriented), ...]; one entry per primer pair when multiplexed.
    """
    if stage == 'single_cell':
        raise RuntimeError('{}: single-cell Iso-Seq is not supported'.format(run))
    if stage in ('flnc', 'clustered'):
        return [(run, src, True)]
    if stage == 'unknown':
        print('WARNING: {}: Iso-Seq stage unknown; aligning without assuming read orientation '
              '(set --isoseq-stage to override)'.format(run))
        return [(run, src, False)]
    if not src.endswith('.bam'):
        if stage == 'subreads':
            raise RuntimeError('{}: subreads in FASTQ/FASTA cannot be turned into HiFi reads; '
                               'the original subreads BAM is needed'.format(run))
        return [(run, src, stage == 'fl')]        # lima/refine are only run on PacBio BAMs
    if stage == 'subreads':
        hifi = path.join(work_dir, run + '.ccs.bam')
        print('Running ccs ...')
        run_logged(['ccs', src, hifi, '--min-rq', '0.9', '-j', threads],
                   path.join(work_dir, run + '.ccs'))
        src, stage = hifi, 'hifi'
    if not primers:
        print('WARNING: {}: no primer set given or found; aligning {} reads without '
              'orientation'.format(run, stage))
        return [(run, src, stage == 'fl')]
    if stage in ('hifi', 'sreads'):
        print('Removing primers (lima) ...')
        cmd = ['lima', src, primers, path.join(work_dir, run + '.fl.bam'), '--isoseq', '-j', threads]
        if count_fasta_records(primers) > 2:
            cmd += ['--peek-guess', '--overwrite-biosample-names']
        run_logged(cmd, path.join(work_dir, run + '.lima'))
        fl_bams = sorted(glob.glob(path.join(work_dir, run + '.fl.*--*.bam')))
        if not fl_bams:
            raise RuntimeError('{}: lima found no full-length reads; wrong primer set, or primers '
                               'already removed (try --isoseq-stage fl)'.format(run))
    else:
        fl_bams = [src]                                   # stage == 'fl'
    results = []
    for fl in fl_bams:
        m = re.search(r'\.fl\.(.+--.+)\.bam$', path.basename(fl))
        label = run + ('_' + _clean_name(m.group(1)) if m and len(fl_bams) > 1 else '')
        flnc = path.join(work_dir, label + '.flnc.bam')
        print('Refining {} (isoseq refine) ...'.format(label))
        cmd = [isoseq_cmd(), 'refine', fl, primers, flnc, '-j', threads]
        if require_polya:
            cmd.append('--require-polya')
        run_logged(cmd, path.join(work_dir, label + '.refine'))
        n_in, n_out = count_bam_records(fl, threads), count_bam_records(flnc, threads)
        print('  refine kept {}/{} reads'.format(n_out, n_in))
        # refine can exit 0 with no output, so check the read count directly
        if n_out == 0 or n_out < 0.1 * n_in:
            raise RuntimeError('{}: refine kept {}/{} reads. Primers may still be present, the primer '
                               'set may be wrong, or the library may lack poly(A){}'.format(
                                   label, n_out, n_in,
                                   ' (try without --require-polya)' if require_polya else ''))
        results.append((label, flnc, True))
    return results


def build_minimap2_index(genome, mmi_path, threads):
    if path.exists(mmi_path):
        print('minimap2 index found, skipping build')
        return
    # keep the genome in one index part: a multi-part index gives incorrect MAPQ
    batch = '{}G'.format(max(8, int(path.getsize(genome) / 1e9) + 1))
    print('Building minimap2 index...')
    # log name uses '_' so the cleanup glob genome_file_name + '.*' keeps it (same as HISAT2)
    run_logged(['minimap2', '-x', 'splice:hq', '-I', batch, '-t', threads, '-d', mmi_path, genome],
               mmi_path[:-4] + '_minimap2-index')


def align_long_reads(reads, mmi_path, oriented, out_bam, threads, sort_mem, log_prefix, junc_bed=None):
    """minimap2 splice:hq (with -uf only for oriented reads), piped into samtools sort."""
    mm_threads = str(max(1, int(threads) - 1))      # minimap2 adds its own I/O thread
    cmd = ['minimap2', '-ax', 'splice:hq'] + (['-uf'] if oriented else [])
    if junc_bed:
        cmd += ['--junc-bed', junc_bed]
    cmd += ['--secondary=no', '-t', mm_threads, mmi_path, reads]
    with open(log_prefix + '.minimap2.errlog', 'w') as f_err:
        mm2 = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=f_err)
        try:
            subprocess.run(['samtools', 'sort', '-@', threads, '-m', sort_mem,
                            '-T', out_bam + '.tmp', '-o', out_bam, '-'],
                           stdin=mm2.stdout, check=True)
        finally:
            mm2.stdout.close()
            rc = mm2.wait()
    if rc != 0:
        raise RuntimeError('minimap2 failed; see ' + log_prefix + '.minimap2.errlog')


def add_xs_from_ts(in_bam, out_bam, threads):
    """minimap2's ts tag is relative to the read; XS (used by regtools -s XS) is relative
    to the genome. Record order is unchanged, so the BAM stays sorted."""
    import pysam
    flip = {'+': '-', '-': '+'}
    with pysam.AlignmentFile(in_bam, 'rb', threads=int(threads)) as fin, \
         pysam.AlignmentFile(out_bam, 'wb', template=fin, threads=int(threads)) as fout:
        for r in fin:
            if not r.is_unmapped and r.has_tag('ts') and not r.has_tag('XS'):
                ts = r.get_tag('ts')
                if ts in flip:
                    r.set_tag('XS', flip[ts] if r.is_reverse else ts, value_type='A')
            fout.write(r)


def merge_bams(bams, out_bam, threads):
    """Merge coordinate-sorted BAMs (samtools; avoids Picard validation of long-read records)."""
    print('Combining {} BAM files ...'.format(len(bams)))
    subprocess.run(['samtools', 'merge', '-f', '-@', threads, '-o', out_bam] + bams, check=True)


def run_isoseq_sample(run, work_dir, local_file, args, mmi_path, sort_mem):
    """Locate/download input, preprocess, align, add XS. Returns [(label, bam), ...]."""
    os.makedirs(work_dir, exist_ok=True)
    threads = args.threads_num
    if local_file is not None:
        src = local_file[0]                 # read in place; never copied or linked
    else:
        print('downloading sra files...')
        run_logged(['fasterq-dump', '-O', work_dir, '-t', os.getcwd(), run],
                   path.join(work_dir, run + '.fastq-dump'))
        hits = sorted(glob.glob(path.join(work_dir, run + '*.fastq')))
        if not hits:
            raise RuntimeError('fasterq-dump produced no FASTQ for ' + run)
        src = hits[0]
    stage = getattr(args, 'isoseq_stage', None) or 'auto'
    if stage == 'auto':
        stage = detect_isoseq_stage(src)
    print('{}: Iso-Seq input stage: {}'.format(run, stage))
    primers = resolve_primers(getattr(args, 'isoseq_primers', None), src)
    out = []
    for label, reads, oriented in prepare_isoseq_reads(src, stage, primers, work_dir, run, threads,
                                                       getattr(args, 'require_polya', False)):
        if reads.endswith('.bam'):          # minimap2 needs FASTA/FASTQ
            fq = path.join(work_dir, label + '.reads.fastq')
            subprocess.run(['samtools', 'fastq', '-@', threads, '-0', fq, reads],
                           check=True, stderr=subprocess.DEVNULL)
            reads = fq
        print('Aligning {} ({}) ...'.format(label, 'oriented, -uf' if oriented else 'unoriented'))
        sorted_bam = path.join(work_dir, label + '.sorted.bam')
        align_long_reads(reads, mmi_path, oriented, sorted_bam, threads, sort_mem,
                         path.join(work_dir, label), getattr(args, 'junc_bed', None))
        tagged = path.join(work_dir, label + '.aligned.bam')
        add_xs_from_ts(sorted_bam, tagged, threads)
        os.remove(sorted_bam)
        out.append((label, tagged))
    return out


# ---------------------------------------------------------------------------
# Per-run preprocessing: QC, trimming, normalization (short reads)
# ---------------------------------------------------------------------------
def run_pipeline(run, genome, outdir, layout, platform, model, threads, mem_gb, local_fastq=None):
    # create the output folder
    output_prefix = path.join(outdir, run)
    os.mkdir(output_prefix)
    if platform in UNSUPPORTED_PLATFORMS or is_long_read(platform):
        return (False, 'Platform {} is not supported by the short-read pipeline'.format(platform), '')
    sra_file_name = run
    if local_fastq is not None:
        print('staging local fastq files...')
        fq1, fq2 = local_fastq
        if layout == 'SINGLE':
            stage_local_fastq(fq1, path.join(output_prefix, sra_file_name + '.fastq'))
        else:
            stage_local_fastq(fq1, path.join(output_prefix, sra_file_name + '_1.fastq'))
            stage_local_fastq(fq2, path.join(output_prefix, sra_file_name + '_2.fastq'))
    else:
        # download SRA files and convert SRA file to fastq file(s)
        print('downloading sra files...')
        with open(path.join(output_prefix, sra_file_name + '.fastq-dump.log'), 'w') as f_stdout, \
             open(path.join(output_prefix, sra_file_name + '.fastq-dump.errlog'), 'w') as f_stderr:
            subprocess.run(['fasterq-dump', '-O', output_prefix, '-t', os.getcwd(), run],
                           stdout=f_stdout, stderr=f_stderr)
    # Check if the SRA file is correct or not first
    if layout == 'PAIRED' and (not path.exists(
            path.join(
                output_prefix, sra_file_name + '_1.fastq')) or not path.exists(
                    path.join(output_prefix, sra_file_name + '_2.fastq'))):
        return (
            False,
            "run {} doesn't have paired data. It's not processed.".format(run), '')
    # Run FastQC first
    # Then, use Trimmomatic to do trimming
    # In the last step, perfom normalizing using bbnorm
    fastqc_path = get_fastqc_path()
    trimmomatic_jar_path = get_trimmomatic_jar_path()
    # Trimmomatic needs little heap; cap it so the JVM default (1/4 of node RAM) is never used
    trim_xmx = java_xmx(min(mem_gb, 10))
    # BBTools would otherwise size their heap from the whole node's RAM
    bb_xmx = java_xmx(mem_gb)
    if layout == 'SINGLE':
        print('QC ...')
        f_stdout = open(
            path.join(output_prefix, sra_file_name + '.fastqc.log'), 'w')
        f_stderr = open(
            path.join(output_prefix, sra_file_name + '.fastqc.errlog'), 'w')
        subprocess.run(
            [
                fastqc_path, '--outdir', output_prefix,
                path.join(output_prefix, sra_file_name + '.fastq')
            ],
            stdout=f_stdout,
            stderr=f_stderr)
        with ZipFile(
                path.join(output_prefix, sra_file_name + '_fastqc.zip'),
                'r') as zip_ref:
            zip_ref.extractall(output_prefix)
        f_stdout.close()
        f_stderr.close()
        # Trimming with trimmomatic
        print('Trimming ...')
        f_stdout = open(
            path.join(output_prefix, sra_file_name + '.trimmomatic.log'), 'w')
        f_stderr = open(
            path.join(output_prefix, sra_file_name + '.trimmomatic.errlog'),
            'w')
        # Element runs are listed under their own platform in SRA, so match them by model
        if (platform == 'ILLUMINA' and (model.startswith('Illumina HiSeq')
                                        or model.startswith('Illumina MiSeq'))) \
                or model.startswith('Element AVITI'):
            subprocess.run(
                [
                    'java', trim_xmx, '-jar', trimmomatic_jar_path, 'SE', '-phred33',
                    path.join(output_prefix, sra_file_name + '.fastq'),
                    path.join(output_prefix, 'output.fastq'), 'ILLUMINACLIP:' +
                    get_trimmomatic_adapter_path('TruSeq3-SE.fa') + ':2:30:10',
                    'LEADING:30', 'TRAILING:30', 'SLIDINGWINDOW:4:15',
                    'MINLEN:36', 'TOPHRED33'
                ],
                stdout=f_stdout,
                stderr=f_stderr)
        elif platform == 'ILLUMINA' and model.startswith(
                'Illumina Genome Analyzer II'):
            subprocess.run(
                [
                    'java', trim_xmx, '-jar', trimmomatic_jar_path, 'SE', '-phred33',
                    path.join(output_prefix, sra_file_name + '.fastq'),
                    path.join(output_prefix, 'output.fastq'), 'ILLUMINACLIP:' +
                    get_trimmomatic_adapter_path('TruSeq2-SE.fa') + ':2:30:10',
                    'LEADING:30', 'TRAILING:30', 'SLIDINGWINDOW:4:15',
                    'MINLEN:36', 'TOPHRED33'
                ],
                stdout=f_stdout,
                stderr=f_stderr)
        else:
            # Use adapter file from BBMap for other platforms and models.
            subprocess.run(
                [
                    'java', trim_xmx, '-jar', trimmomatic_jar_path, 'SE', '-phred33',
                    path.join(output_prefix, sra_file_name + '.fastq'),
                    path.join(output_prefix, 'output.fastq'),
                    'ILLUMINACLIP:' + get_bbmap_adapter_path() + ':2:30:10',
                    'LEADING:30', 'TRAILING:30', 'SLIDINGWINDOW:4:15',
                    'MINLEN:36', 'TOPHRED33'
                ],
                stdout=f_stdout,
                stderr=f_stderr)
        f_stdout.close()
        f_stderr.close()
        # Normalizing
        print('Normalizing ...')
        subprocess.run([get_bbmap_command_path('bbnorm.sh'), bb_xmx, 'qin=33',
                        'in=' + path.join(output_prefix, 'output.fastq'),
                        'out=' + path.join(output_prefix, 'normalized.fastq'), 'target=' + '100', 'prefilter=t',
                        'threads=' + threads], check=True)
        return (True, '', 'single')
    elif layout == 'PAIRED':
        print('QC ...')
        f_stdout = open(
            path.join(output_prefix, sra_file_name + '_1.fastqc.log'), 'w')
        f_stderr = open(
            path.join(output_prefix, sra_file_name + '_1.fastqc.errlog'), 'w')
        subprocess.run(
            [
                fastqc_path, '--outdir', output_prefix,
                path.join(output_prefix, sra_file_name + '_1.fastq')
            ],
            stdout=f_stdout,
            stderr=f_stderr)
        f_stdout.close()
        f_stderr.close()
        f_stdout = open(
            path.join(output_prefix, sra_file_name + '_2.fastqc.log'), 'w')
        f_stderr = open(
            path.join(output_prefix, sra_file_name + '_2.fastqc.errlog'), 'w')
        subprocess.run(
            [
                fastqc_path, '--outdir', output_prefix,
                path.join(output_prefix, sra_file_name + '_2.fastq')
            ],
            stdout=f_stdout,
            stderr=f_stderr)
        with ZipFile(
                path.join(output_prefix, sra_file_name + '_1_fastqc.zip'),
                'r') as zip_ref:
            zip_ref.extractall(output_prefix)
        with ZipFile(
                path.join(output_prefix, sra_file_name + '_2_fastqc.zip'),
                'r') as zip_ref:
            zip_ref.extractall(output_prefix)
        f_stdout.close()
        f_stderr.close()
        # Trimming with trimmomatic
        print('Trimming ...')
        f_stdout = open(
            path.join(output_prefix, sra_file_name + '.trimmomatic.log'), 'w')
        f_stderr = open(
            path.join(output_prefix, sra_file_name + '.trimmomatic.errlog'),
            'w')
        # Element runs are listed under their own platform in SRA, so match them by model
        if (platform == 'ILLUMINA' and (model.startswith('Illumina HiSeq')
                                        or model.startswith('Illumina MiSeq'))) \
                or model.startswith('Element AVITI'):
            subprocess.run(
                [
                    'java', trim_xmx, '-jar', trimmomatic_jar_path, 'PE', '-phred33',
                    path.join(output_prefix, sra_file_name + '_1.fastq'),
                    path.join(output_prefix, sra_file_name + '_2.fastq'),
                    path.join(output_prefix, 'output_1.fastq'),
                    path.join(output_prefix, 'output_1_un.fastq'),
                    path.join(output_prefix, 'output_2.fastq'),
                    path.join(output_prefix,
                              'output_2_un.fastq'), 'ILLUMINACLIP:' +
                    get_trimmomatic_adapter_path('TruSeq3-PE.fa') + ':2:30:10',
                    'LEADING:30', 'TRAILING:30', 'SLIDINGWINDOW:4:15',
                    'MINLEN:36', 'TOPHRED33'
                ],
                stdout=f_stdout,
                stderr=f_stderr)
        elif platform == 'ILLUMINA' and model.startswith(
                'Illumina Genome Analyzer II'):
            subprocess.run(
                [
                    'java', trim_xmx, '-jar', trimmomatic_jar_path, 'PE', '-phred33',
                    path.join(output_prefix, sra_file_name + '_1.fastq'),
                    path.join(output_prefix, sra_file_name + '_2.fastq'),
                    path.join(output_prefix, 'output_1.fastq'),
                    path.join(output_prefix, 'output_1_un.fastq'),
                    path.join(output_prefix, 'output_2.fastq'),
                    path.join(output_prefix,
                              'output_2_un.fastq'), 'ILLUMINACLIP:' +
                    get_trimmomatic_adapter_path('TruSeq2-PE.fa') + ':2:30:10',
                    'LEADING:30', 'TRAILING:30', 'SLIDINGWINDOW:4:15',
                    'MINLEN:36', 'TOPHRED33'
                ],
                stdout=f_stdout,
                stderr=f_stderr)
        else:
            # use BBTool (BBMerge) to determine the adapter first, then run the Trimmomatic
            f_bbmap_stdout = open(
                path.join(output_prefix, sra_file_name + '.bbmap.log'), 'w')
            f_bbmap_stderr = open(
                path.join(output_prefix, sra_file_name + '.bbmap.errlog'), 'w')
            subprocess.run(
                [
                    get_bbmap_command_path('bbmerge.sh'), bb_xmx, 'in1=' + path.join(
                        output_prefix, sra_file_name + '_1.fastq'), 'in2=' +
                    path.join(output_prefix, sra_file_name + '_2.fastq'),
                    'outa=' + path.join(output_prefix, 'adapters.fa')
                ],
                stdout=f_bbmap_stdout,
                stderr=f_bbmap_stderr)
            f_bbmap_stdout.close()
            f_bbmap_stderr.close()
            subprocess.run(
                [
                    'java', trim_xmx, '-jar', trimmomatic_jar_path, 'PE', '-phred33',
                    path.join(output_prefix, sra_file_name + '_1.fastq'),
                    path.join(output_prefix, sra_file_name + '_2.fastq'),
                    path.join(output_prefix, 'output_1.fastq'),
                    path.join(output_prefix, 'output_1_un.fastq'),
                    path.join(output_prefix, 'output_2.fastq'),
                    path.join(output_prefix, 'output_2_un.fastq'),
                    'ILLUMINACLIP:' + path.join(output_prefix, 'adapters.fa') +
                    ':2:30:10', 'LEADING:30', 'TRAILING:30',
                    'SLIDINGWINDOW:4:15', 'MINLEN:36', 'TOPHRED33'
                ],
                stdout=f_stdout,
                stderr=f_stderr)
        f_stdout.close()
        f_stderr.close()
        # Normalizing
        print('Normalizing ...')
        subprocess.run([get_bbmap_command_path('repair.sh'), bb_xmx,
                        'in1=' + path.join(output_prefix, 'output_1.fastq'), 'in2=' + path.join(output_prefix, 'output_2.fastq'),
                        'out1=' + path.join(output_prefix, 'fixed_output_1.fastq'), 'out2=' + path.join(output_prefix, 'fixed_output_2.fastq'),
                        'outsingle=' + path.join(output_prefix, 'orphans.fastq')], check=True)
        subprocess.run([get_bbmap_command_path('bbnorm.sh'), bb_xmx, 'qin=33',
                        'in1=' + path.join(output_prefix, 'fixed_output_1.fastq'), 'in2=' + path.join(output_prefix, 'fixed_output_2.fastq'),
                        'out1=' + path.join(output_prefix, 'normalized_1.fastq'), 'out2=' + path.join(output_prefix, 'normalized_2.fastq'),
                        'target=' + '100', 'prefilter=t', 'threads=' + threads], check=True)
        return (True, '', 'paired')
    return (False, 'unknown library layout "{}" for run {}'.format(layout, run), '')


# ---------------------------------------------------------------------------
# Alignment and output helpers
# ---------------------------------------------------------------------------
def merge_files(files, outdir, xmx='-Xmx4g'):  # merge sam/bam files
    print('Combining the sam/bam files ...')
    args = [
        'java', xmx, '-jar',
        get_picard_jar_path(), 'MergeSamFiles',
        'O=' + path.join(outdir, 'output.bam'),
    ]
    args += ['I=' + f for f in files]
    with open(path.join(outdir, 'out.log'), 'a') as f_stdout, \
         open(path.join(outdir, 'out.errlog'), 'a') as f_stderr:
        result = subprocess.run(args, stdout=f_stdout, stderr=f_stderr)
    if result.returncode != 0:
        raise RuntimeError(
            'Picard MergeSamFiles failed (exit code {}); see {}'.format(
                result.returncode, path.join(outdir, 'out.errlog')))
    print('Finished combining the sam/bam files')


def build_hisat2_index(genome, index_prefix, threads):
    """Build the HISAT2 index once per run; skip if it already exists."""
    # .ht2 for genomes < ~4 Gb, .ht2l for larger genomes
    if path.exists(index_prefix + '.1.ht2') or path.exists(index_prefix + '.1.ht2l'):
        print('HISAT2 index found, skipping build')
        return
    print('Building HISAT2 index...')
    # Log names use '_' (not '.') so the cleanup glob genome_file_name + '.*' won't delete them
    with open(index_prefix + '_hisat2-build.log', 'w') as f_out, \
         open(index_prefix + '_hisat2-build.errlog', 'w') as f_err:
        subprocess.run([get_hisat2_command_path('hisat2-build'), '-p', str(threads),
                        genome, index_prefix],
                       stdout=f_out, stderr=f_err, check=True)


def is_coordinate_sorted(bam_path):
    """True if the BAM header's @HD line declares SO:coordinate."""
    header = subprocess.run(['samtools', 'view', '-H', bam_path],
                            capture_output=True, text=True, check=True).stdout
    for line in header.splitlines():
        if line.startswith('@HD'):
            return 'SO:coordinate' in line.split('\t')
    return False


def ensure_coordinate_sorted(bam_path, threads, sort_mem):
    """Sort bam_path in place only if its header says it isn't coordinate-sorted."""
    if is_coordinate_sorted(bam_path):
        print('BAM is already coordinate-sorted, skipping sort')
        return
    print('Sorting bam file...')
    tmp_path = bam_path + '.sorting.bam'
    subprocess.run(['samtools', 'sort', '-@', str(threads), '-m', sort_mem,
                    '-o', tmp_path, bam_path],
                   check=True)
    os.replace(tmp_path, bam_path)


def make_bigwig(bam_path, bigwig_path, threads):
    """Run bam_to_bigwig.py (unmodified) and verify that it actually worked."""
    # 1. CSI index, so bam_to_bigwig.py skips its own pysam.index() (.bai) step
    subprocess.run(['samtools', 'index', '-c', '-@', str(threads), bam_path],
                   check=True)
    stale_bai = bam_path + '.bai'
    if path.exists(stale_bai):
        os.remove(stale_bai)   # a .bai would make the script re-index
    # 2. Remove old output so the script never reaches its interactive prompt
    if path.exists(bigwig_path):
        os.remove(bigwig_path)
    # 3. Run the script; stdin=DEVNULL guarantees it can never hang on input()
    subprocess.run(['python3', get_bam_to_bigwig_path(), bam_path,
                    '-o', bigwig_path],
                   stdin=subprocess.DEVNULL)
    # 4. The script exits 0 even on failure, so check the result directly
    if not path.exists(bigwig_path) or path.getsize(bigwig_path) == 0:
        prefix = path.splitext(bam_path)[0]
        for leftover in (prefix + '-filtered.bam', prefix + '.wig',
                         prefix + '.sizes'):
            if path.exists(leftover):
                os.remove(leftover)
        raise RuntimeError('bam_to_bigwig.py did not produce ' + bigwig_path)


def finalize_tracks(bam, work_dir, out_name, threads):
    """bigWig + CSI, rename to out_name, junction BED. bam must be coordinate-sorted."""
    print('Generating bigwig file...')
    make_bigwig(bam, path.join(work_dir, 'output.bigwig'), threads)
    final_bam = path.join(work_dir, out_name + '.bam')
    os.rename(bam, final_bam)
    os.rename(bam + '.csi', final_bam + '.csi')
    os.rename(path.join(work_dir, 'output.bigwig'), path.join(work_dir, out_name + '.bigwig'))
    print('Extracting junctions...')
    subprocess.run([get_regtools_path(), 'junctions', 'extract', '-m', '20', '-s', 'XS',
                    '-o', path.join(work_dir, out_name + '.bed'), final_bam], check=True)


def write_source(source_path, scientific_name, assembly, date, runs):
    """Source.txt: scientific name, assembly, date, then one run/sample per line."""
    with open(source_path, 'w') as f:
        f.write(scientific_name + '\n' + assembly + '\n' + date + '\n')
        for run in runs:
            f.write(run + '\n')


def cleanup_run_dir(run_dir, run, keep_long_intermediates=False):
    """Remove FASTQ copies and FastQC zips/folders, plus long-read intermediates."""
    # For local plain FASTQs these are symlinks, so the originals are untouched
    for fq in glob.glob(path.join(run_dir, '*.fastq')):
        os.remove(fq)
    for item in glob.glob(path.join(run_dir, run + '_*_fastqc*')):
        if path.isdir(item):
            shutil.rmtree(item)
        elif path.exists(item):
            os.remove(item)
    if not keep_long_intermediates:
        for pattern in LONG_READ_TEMP:
            for f in glob.glob(path.join(run_dir, pattern)):
                if path.isfile(f):
                    os.remove(f)


def align_sample(work_dir, layout, index_prefix, out_name, threads, sort_mem, keep_temp):
    """Align one sample's normalized reads; write <out_name>.bam/.bam.csi/.bigwig/.bed in work_dir."""
    sam = path.join(work_dir, 'aligned.sam')
    bam = path.join(work_dir, 'output.bam')
    cmd = [get_hisat2_command_path('hisat2'), '--dta-cufflinks', '--no-mixed', '--no-discordant',
           '-p', threads, '-x', index_prefix]
    if layout == 'single':
        cmd += ['-U', path.join(work_dir, 'normalized.fastq')]
    else:
        cmd += ['-1', path.join(work_dir, 'normalized_1.fastq'),
                '-2', path.join(work_dir, 'normalized_2.fastq')]
    cmd += ['-S', sam]
    print('Aligning ...')
    with open(path.join(work_dir, 'hisat2.log'), 'w') as f_out, \
         open(path.join(work_dir, 'hisat2.errlog'), 'w') as f_err:
        subprocess.run(cmd, stdout=f_out, stderr=f_err, check=True)
    print('Sorting ...')
    with open(path.join(work_dir, 'samtools.log'), 'w') as f_out, \
         open(path.join(work_dir, 'samtools.errlog'), 'w') as f_err:
        subprocess.run(['samtools', 'sort', '-@', threads, '-m', sort_mem, '-O', 'bam',
                        '-T', path.join(work_dir, 'sort_tmp'), '-o', bam, sam],
                       stdout=f_out, stderr=f_err, check=True)
    if not keep_temp:
        os.remove(sam)
    finalize_tracks(bam, work_dir, out_name, threads)


def read_sam_errors(file_path):
    warns = set()
    errors = set()
    with open(file_path) as f:
        for line in islice(f, 4, None):
            temp = line.split('\t')[0]
            if 'ERROR' in temp:
                errors.add(temp.lstrip('ERROR:'))
            elif 'WARNING' in temp:
                warns.add(temp.lstrip('WARNING:'))
            elif temp == '\n':
                break
    return (errors, warns)


def concat_files(files, dest):
    with open(dest, 'w') as outfile:
        for fname in files:
            with open(fname) as infile:
                shutil.copyfileobj(infile, outfile)


def process_short_merged(runs, platforms, models, layouts, local_files, base_dir, genome,
                         genome_file_name, index_prefix, out_name, args, sort_mem):
    """Merged-mode short-read path. Returns True if tracks were written."""
    threads = args.threads_num
    single, paired1, paired2 = [], [], []
    for run, platform, model, layout, local_fastq in zip(runs, platforms, models, layouts, local_files):
        if is_long_read(platform):
            continue
        print('Processing the file: {}'.format(run))
        ok, err, lay = run_pipeline(run=run, genome=genome, outdir=base_dir, layout=layout,
                                    platform=platform, model=model, threads=threads,
                                    mem_gb=args.mem_gb, local_fastq=local_fastq)
        if not ok:
            print(err)
            continue
        if lay == 'single':
            single.append(path.join(base_dir, run, 'normalized.fastq'))
        else:
            paired1.append(path.join(base_dir, run, 'normalized_1.fastq'))
            paired2.append(path.join(base_dir, run, 'normalized_2.fastq'))
    merged_se = path.join(base_dir, 'merged_normalized.fastq')
    merged_1 = path.join(base_dir, 'merged_normalized_1.fastq')
    merged_2 = path.join(base_dir, 'merged_normalized_2.fastq')
    jobs = []
    if single:
        concat_files(single, merged_se)
        jobs.append(('single', ['-U', merged_se]))
    if paired1:
        concat_files(paired1, merged_1)
        concat_files(paired2, merged_2)
        jobs.append(('paired', ['-1', merged_1, '-2', merged_2]))
    bams = []
    for kind, reads in jobs:
        build_hisat2_index(genome, index_prefix, threads)      # skipped if already built
        sam = path.join(base_dir, kind + '_output.sam')
        bam = path.join(base_dir, kind + '_output.bam')
        log = path.join(base_dir, genome_file_name + '_' + kind)
        print('Aligning {} file...'.format(kind))
        with open(log + '.hisat2.log', 'w') as f_out, open(log + '.hisat2.errlog', 'w') as f_err:
            subprocess.run([get_hisat2_command_path('hisat2'), '--dta-cufflinks', '--no-mixed',
                            '--no-discordant', '-p', threads, '-x', index_prefix] + reads + ['-S', sam],
                           stdout=f_out, stderr=f_err)
        if not path.exists(sam):
            continue
        with open(log + '.samtools.log', 'w') as f_out, open(log + '.samtools.errlog', 'w') as f_err:
            subprocess.run(['samtools', 'sort', '-@', threads, '-m', sort_mem, '-o', bam, '-O', 'bam',
                            '-T', path.join(base_dir, kind + '_output'), sam],
                           stdout=f_out, stderr=f_err)
        if path.exists(bam):
            bams.append(bam)
    final_bam = path.join(base_dir, 'output.bam')
    if len(bams) == 2:
        print('Start merging single and paired output files...')
        merge_files(bams, base_dir, java_xmx(args.mem_gb))
    elif bams:
        kind = 'SINGLE' if bams[0].endswith('single_output.bam') else 'PAIRED'
        print('The layout of all files is {}, skip merging process...'.format(kind))
        os.rename(bams[0], final_bam)
    if not path.exists(final_bam):
        print('ERROR: no RNA-Seq alignments were produced; check the logs in {} and its run folders'.format(base_dir))
        return False
    ensure_coordinate_sorted(final_bam, threads, sort_mem)
    finalize_tracks(final_bam, base_dir, out_name, threads)
    return True


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
if __name__ == '__main__':
    # Print each line as it is written, so a combined Slurm log keeps prints and errors in order
    try:
        sys.stdout.reconfigure(line_buffering=True)
    except AttributeError:
        pass
    print('RNAseq_annotate.py: {}'.format(path.abspath(__file__)))
    # parse the arguments, exclude the script name
    args = parse_args(argv[1:])
    per_sample = getattr(args, 'per_sample', False)
    wanted_samples = getattr(args, 'samples', None)
    input_prefix = getattr(args, 'input_prefix', False)
    # use the CPUs and memory actually allocated to this job (Slurm/Apptainer aware)
    args.threads_num = resolve_threads(getattr(args, 'threads_num', None))
    print('Using {} threads'.format(args.threads_num))
    args.mem_gb = resolve_mem_gb(getattr(args, 'mem_gb', None))
    sort_mem = sort_mem_per_thread(args.mem_gb, args.threads_num)
    print('Using {:.0f} GB memory limit (BBTools {}, samtools sort -m {} per thread)'.format(
        args.mem_gb, java_xmx(args.mem_gb), sort_mem))
    # convert many arguments to absolute path
    if not path.isabs(args.outdir):
        args.outdir = path.abspath(args.outdir)
    if args.input and not path.isabs(args.input):
        args.input = path.abspath(args.input)
    if not path.isabs(args.genome):
        args.genome = path.abspath(args.genome)
    if getattr(args, 'isoseq_primers', None):
        args.isoseq_primers = path.abspath(args.isoseq_primers)
    if getattr(args, 'junc_bed', None):
        args.junc_bed = path.abspath(args.junc_bed)
    base_dir = path.join(args.outdir, args.name)
    if path.exists(base_dir):
        print('ERROR: output folder already exists: {}\n'
              'Remove it or choose another -n/--name.'.format(base_dir))
        exit(1)

    # ---- gather runs/samples (before creating anything, so input errors leave no folder) ----
    if args.fastq_dir:
        # Local mode: metadata comes from the command line, files from the directory
        if is_long_read(args.platform):
            samples = discover_local_long_reads(args.fastq_dir)
        else:
            samples = discover_local_fastq(args.fastq_dir)
        if wanted_samples:
            found = {s[0] for s in samples}
            missing = sorted(set(wanted_samples) - found)
            if missing:
                print('Sample(s) not found in {}: {}'.format(args.fastq_dir, ', '.join(missing)))
                print('Detected samples: {}'.format(', '.join(sorted(found))))
                exit(1)
            samples = [s for s in samples if s[0] in set(wanted_samples)]
            print('Processing only: {}'.format(', '.join(s[0] for s in samples)))
        runs = [s[0] for s in samples]
        layouts = [s[1] for s in samples]
        local_files = [(s[2], s[3]) for s in samples]
        platforms = [args.platform] * len(runs)
        models = [args.model] * len(runs)
        scientific_names = [args.species] * len(runs)
    else:
        # SRA mode: metadata TSV from the NCBI pull
        with open(args.input) as f:
            col_names = f.readline().rstrip('\n').split('\t')
            required = ['Run', 'Platform', 'Model', 'LibraryLayout', 'ScientificName']
            missing = [c for c in required if c not in col_names]
            if missing:
                print('Missing column(s) in input tsv file: {}'.format(', '.join(missing)))
                exit(1)
            run_ind = col_names.index('Run')
            platform_ind = col_names.index('Platform')
            model_ind = col_names.index('Model')
            layout_ind = col_names.index('LibraryLayout')
            scientific_name_ind = col_names.index('ScientificName')
            print('Checking the input tsv file: {}'.format(args.input))
            runs = []
            platforms = []
            models = []
            layouts = []
            scientific_names = []
            for line in f:
                if not line.strip():
                    continue   # skip blank lines
                temp = line.rstrip('\n').split('\t')
                runs.append(temp[run_ind])
                platforms.append(temp[platform_ind])
                models.append(temp[model_ind])
                layouts.append(temp[layout_ind])
                scientific_names.append(temp[scientific_name_ind])
        if not runs:
            print('No runs found in {}'.format(args.input))
            exit(1)
        # check the amount of sra files in tsv
        if len(runs) > args.MaximumSRA:
            print('The amount of sra files is more than {}'.format(args.MaximumSRA))
            print('Randomly pick {} sra files for downloading'.format(args.MaximumSRA))
            random_sra = random.sample(range(0, len(runs)), args.MaximumSRA)
            # randomly pick the maximum amount of sra files to download
            runs = [runs[i] for i in random_sra]
            platforms = [platforms[i] for i in random_sra]
            models = [models[i] for i in random_sra]
            layouts = [layouts[i] for i in random_sra]
            scientific_names = [scientific_names[i] for i in random_sra]
        local_files = [None] * len(runs)
    # Clean scientific names so Source.txt always has the plain form (no underscores)
    scientific_names = [normalize_scientific_name(n) for n in scientific_names]
    date = datetime.datetime.now().strftime("%Y-%m-%d")

    # ---- drop unsupported platforms, then split short-read and Iso-Seq runs ----
    keep = [i for i, p in enumerate(platforms) if (p or '').upper() not in UNSUPPORTED_PLATFORMS]
    if len(keep) < len(runs):
        keep_set = set(keep)
        print('Skipping unsupported platform(s): {}'.format(
            ', '.join('{} ({})'.format(runs[i], platforms[i])
                      for i in range(len(runs)) if i not in keep_set)))
        runs, platforms, models, layouts, scientific_names, local_files = (
            [lst[i] for i in keep]
            for lst in (runs, platforms, models, layouts, scientific_names, local_files))
        if not runs:
            print('ERROR: no supported runs left')
            exit(1)
    long_set = {r for r, p in zip(runs, platforms) if is_long_read(p)}
    short_runs = [r for r in runs if r not in long_set]
    long_runs = [r for r in runs if r in long_set]
    if long_runs:
        print('Iso-Seq runs: {}'.format(', '.join(long_runs)))

    # ---- decide output names now, so a bad name fails before any processing ----
    # [Genus_species(_subspecies)]_[assembly_name]_RNA-Seq-alignments_[date]
    # [Genus_species(_subspecies)]_[assembly_name]_Iso-seq-alignments_[date]
    distinct_names = sorted(set(scientific_names))
    if len(distinct_names) > 1:
        print('WARNING: runs have different scientific names: {}; using "{}" for naming'.format(
            '; '.join(distinct_names), scientific_names[0]))
    try:
        species_prefix = make_name_prefix(scientific_names[0])
    except ValueError as e:
        print('ERROR: {}'.format(e))
        exit(1)
    name_prefix = None
    if not args.Run_prefix:
        if args.prefix:
            name_prefix = args.prefix
            print('Using supplied file name prefix: {}'.format(name_prefix))
        elif input_prefix:
            try:
                if args.fastq_dir:
                    name_prefix = make_input_name_prefix(runs)
                    source = 'common prefix of the input sample names'
                else:
                    name_prefix = make_tsv_name_prefix(args.input)
                    source = 'input TSV file name'
            except ValueError as e:
                print('ERROR: {}. Use --prefix to set a name explicitly.'.format(e))
                exit(1)
            print('File name prefix from {}: {}'.format(source, name_prefix))
        else:
            name_prefix = species_prefix
            print('Derived file name prefix: {}'.format(name_prefix))

    def sample_out_name(sample, kind):
        if args.Run_prefix:
            return _clean_name(sample)
        label = sample_label(sample, [name_prefix, species_prefix])
        return '{}{}_{}_{}_{}'.format(name_prefix, '_' + label if label else '',
                                      args.assembly, kind, date)

    if args.Run_prefix:
        new_name = short_runs[0] if short_runs else None
        iso_name = long_runs[0] if long_runs else None
    else:
        new_name = '{}_{}_{}_{}'.format(name_prefix, args.assembly, RNASEQ_LABEL, date)
        iso_name = '{}_{}_{}_{}'.format(name_prefix, args.assembly, ISOSEQ_LABEL, date)

    if per_sample:
        out_names = {r: sample_out_name(r, ISOSEQ_LABEL if r in long_set else RNASEQ_LABEL)
                     for r in runs}
        if len(set(out_names.values())) != len(out_names):
            print('ERROR: two samples would get the same output name; use -R or rename the files')
            exit(1)
        print('Per-sample mode: {} sample(s), each with its own BAM/CSI/bigWig/BED'.format(len(runs)))
        print('Per-sample output names:')
        for r in runs:
            print('  {:35s} -> {}/{}.*'.format(r, r, out_names[r]))
    else:
        if short_runs:
            print('RNA-Seq output files will be named: {}.*'.format(new_name))
        if long_runs:
            print('Iso-Seq output files will be named: {}{}.*'.format(
                'Iso-seq/' if short_runs else '', iso_name))

    # ---- create the output folder and Source.txt ----
    os.mkdir(base_dir)
    mixed_merged = bool(short_runs and long_runs and not per_sample)
    write_source(path.join(base_dir, 'Source.txt'), scientific_names[0], args.assembly, date,
                 short_runs if mixed_merged else runs)
    # Decompress the gz file, because some of tools don't accept .gz compressed files
    genome = args.genome
    if genome.endswith('.gz'):
        print('Decompressing genome...')
        new_genome_file_name = path.join(base_dir, path.basename(genome)[:-3])  # drop exactly '.gz'
        with gzip.open(genome, 'rb') as f_in:
            with open(new_genome_file_name, 'wb') as f_out:
                shutil.copyfileobj(f_in, f_out)
        genome = new_genome_file_name
    genome_file_name = path.basename(genome)
    # HISAT2 index prefix and minimap2 index (built once, shared by all alignments in this run)
    index_prefix = path.join(base_dir, genome_file_name)
    mmi_path = path.join(base_dir, genome_file_name + '.mmi')   # removed by the cleanup glob

    # =====================================================================
    # Per-sample mode: one complete output set per sample
    # =====================================================================
    if per_sample:
        if short_runs:
            build_hisat2_index(genome, index_prefix, args.threads_num)
        failed = []
        used_names = set(out_names.values())
        for run, platform, model, layout, local_fastq in zip(runs, platforms, models, layouts, local_files):
            print('Processing sample: {}'.format(run))
            run_dir = path.join(base_dir, run)
            try:
                if is_long_read(platform):
                    build_minimap2_index(genome, mmi_path, args.threads_num)
                    for label, bam in run_isoseq_sample(run, run_dir, local_fastq, args,
                                                        mmi_path, sort_mem):
                        name = out_names[run] if label == run else sample_out_name(label, ISOSEQ_LABEL)
                        if label != run and name in used_names:
                            raise RuntimeError('output name collision for ' + label)
                        used_names.add(name)
                        finalize_tracks(bam, run_dir, name, args.threads_num)
                else:
                    ok, err, run_layout = run_pipeline(
                        run=run, genome=genome, outdir=base_dir, layout=layout,
                        platform=platform, model=model, threads=args.threads_num,
                        mem_gb=args.mem_gb, local_fastq=local_fastq)
                    if not ok:
                        raise RuntimeError(err)
                    align_sample(run_dir, run_layout, index_prefix, out_names[run],
                                 args.threads_num, sort_mem, args.tempFile)
                write_source(path.join(run_dir, 'Source.txt'),
                             scientific_names[0], args.assembly, date, [run])
                print('Finished sample {}: {}'.format(run, run_dir))
            except (subprocess.CalledProcessError, RuntimeError, OSError) as e:
                print('ERROR in sample {}: {}'.format(run, e))
                failed.append(run)
            finally:
                if path.isdir(run_dir):
                    cleanup_run_dir(run_dir, run, args.tempFile)   # free disk before the next sample
        if not args.tempFile:
            for f in glob.glob(path.join(base_dir, genome_file_name + '.*')):
                os.remove(f)                        # HISAT2 and minimap2 index files
            if args.genome.endswith('.gz') and path.exists(genome):
                os.remove(genome)                   # decompressed genome copy
        if failed:
            print('Finished with errors in: {}'.format(', '.join(failed)))
            exit(1)
        print('Finished processing (per-sample mode)')
        exit(0)

    # =====================================================================
    # Merged mode (default): one output set for short reads, one for Iso-Seq
    # =====================================================================
    failed = []
    short_ok = True
    if short_runs:
        short_ok = process_short_merged(runs, platforms, models, layouts, local_files, base_dir, genome,
                                        genome_file_name, index_prefix, new_name, args, sort_mem)
    if long_runs:
        # separate folder when mixed, so the two output.bam files never collide
        iso_dir = path.join(base_dir, 'Iso-seq') if short_runs else base_dir
        if iso_dir != base_dir:
            os.mkdir(iso_dir)
            write_source(path.join(iso_dir, 'Source.txt'), scientific_names[0], args.assembly,
                         date, long_runs)
        iso_bams = []
        index_ok = True
        try:
            build_minimap2_index(genome, mmi_path, args.threads_num)
        except subprocess.CalledProcessError as e:
            print('ERROR building minimap2 index: {}'.format(e))
            index_ok = False
        if index_ok:
            for run, platform, local_fastq in zip(runs, platforms, local_files):
                if run not in long_set:
                    continue
                print('Processing the Iso-Seq file: {}'.format(run))
                try:
                    iso_bams += [b for _, b in run_isoseq_sample(run, path.join(base_dir, run),
                                                                 local_fastq, args, mmi_path, sort_mem)]
                except (subprocess.CalledProcessError, RuntimeError, OSError) as e:
                    print('ERROR in {}: {}'.format(run, e))
                    failed.append(run)
        if iso_bams:
            try:
                iso_bam = path.join(iso_dir, 'output.bam')
                if len(iso_bams) == 1:
                    os.rename(iso_bams[0], iso_bam)
                else:
                    merge_bams(iso_bams, iso_bam, args.threads_num)
                ensure_coordinate_sorted(iso_bam, args.threads_num, sort_mem)
                finalize_tracks(iso_bam, iso_dir, iso_name, args.threads_num)
            except (subprocess.CalledProcessError, RuntimeError, OSError) as e:
                print('ERROR producing the Iso-Seq tracks: {}'.format(e))
                failed.append('Iso-Seq set')
        else:
            print('ERROR: no Iso-Seq alignments were produced; check the logs in the run folders')
            failed.append('Iso-Seq set')

    #  remove intermediate files
    # 1. Clean up individual run directories
    for run in runs:
        run_dir = path.join(base_dir, run)
        if path.isdir(run_dir):
            cleanup_run_dir(run_dir, run, args.tempFile)
    # 2. Clean up top-level files if tempFile is False
    if not args.tempFile:
        top_level_files = [
            'single_output.sam', 'single_output.bam',
            'paired_output.sam', 'paired_output.bam',
            'merged_normalized_1.fastq', 'merged_normalized_2.fastq',
            'merged_normalized.fastq'
        ]
        for f in top_level_files:
            f_path = path.join(base_dir, f)
            if path.exists(f_path):
                os.remove(f_path)
        # Remove genome index files (HISAT2 .ht2 files and the minimap2 .mmi)
        for idx_file in glob.glob(path.join(base_dir, genome_file_name + '.*')):
            os.remove(idx_file)
    if failed or not short_ok:
        print('Finished with errors in: {}'.format(
            ', '.join(failed + ([] if short_ok else ['RNA-Seq set']))))
        exit(1)
    print('Finished processing')
