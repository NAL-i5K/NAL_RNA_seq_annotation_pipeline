import argparse
import datetime
import os
import re
import sys

# Processing stages accepted by --isoseq_stage (must match RNAseq_annotate.py)
ISOSEQ_STAGES = ('auto', 'subreads', 'hifi', 'sreads', 'fl', 'flnc', 'clustered')
LONG_READ_PLATFORMS = {'PACBIO_SMRT'}
# Common shorthand -> SRA platform name
PLATFORM_ALIASES = {
    'PACBIO': 'PACBIO_SMRT',
    'ISOSEQ': 'PACBIO_SMRT',
    'ISO-SEQ': 'PACBIO_SMRT',
    'ONT': 'OXFORD_NANOPORE',
    'NANOPORE': 'OXFORD_NANOPORE',
}


def threads_type(value):
    """Accept 'auto' (use all CPUs allocated to the job) or a positive integer."""
    value = str(value).strip().lower()
    if value in ('auto', '0', ''):
        return 'auto'
    try:
        n = int(value)
    except ValueError:
        raise argparse.ArgumentTypeError('must be a positive integer or "auto", got "{}"'.format(value))
    if n < 1:
        raise argparse.ArgumentTypeError('must be a positive integer or "auto", got "{}"'.format(value))
    return str(n)


def mem_type(value):
    """Accept 'auto' (use the job's memory limit) or a positive number of GB."""
    value = str(value).strip().lower()
    if value in ('auto', '0', ''):
        return 'auto'
    try:
        n = float(value)
    except ValueError:
        raise argparse.ArgumentTypeError('must be a number of GB or "auto", got "{}"'.format(value))
    if n <= 0:
        raise argparse.ArgumentTypeError('must be a positive number of GB or "auto", got "{}"'.format(value))
    return str(n)


def prefix_type(value):
    """Validate a user-supplied filename prefix: letters, digits, underscores; case kept."""
    value = value.strip()
    if not re.fullmatch(r'[A-Za-z0-9_]+', value):
        raise argparse.ArgumentTypeError(
            'must contain only letters, digits and underscores, got "{}"'.format(value))
    return value


def sample_type(value):
    """Validate a sample name given with --sample (as detected from -d, without read suffix)."""
    value = value.strip()
    if not value or '/' in value:
        raise argparse.ArgumentTypeError(
            'must be a sample name as detected in -d (no path), got "{}"'.format(value))
    return value


def platform_type(value):
    """Upper-case the platform and map common shorthand (e.g. PacBio -> PACBIO_SMRT)."""
    value = value.strip().upper().replace(' ', '_')
    if not value:
        raise argparse.ArgumentTypeError('platform must not be empty')
    return PLATFORM_ALIASES.get(value, value)


def primer_fasta_type(value):
    """An Iso-Seq primer FASTA: exists, has records, names end in 5p/3p, has both ends."""
    p = os.path.abspath(value)
    if not os.path.isfile(p):
        raise argparse.ArgumentTypeError('primer file not found: {}'.format(value))
    with open(p) as f:
        names = [line[1:].strip().split()[0] for line in f
                 if line.startswith('>') and line[1:].strip()]
    if not names:
        raise argparse.ArgumentTypeError('no FASTA records in primer file {}'.format(value))
    bad = [n for n in names if not re.search(r'(5p|3p)$', n)]
    if bad:
        raise argparse.ArgumentTypeError(
            'primer names must end in 5p or 3p (lima --isoseq naming); bad: {}'.format(', '.join(bad)))
    if not any(n.endswith('5p') for n in names) or not any(n.endswith('3p') for n in names):
        raise argparse.ArgumentTypeError(
            'primer file {} needs at least one 5p and one 3p primer '
            '(check that every header line starts with ">")'.format(value))
    return p


def junc_bed_type(value):
    """Annotation for minimap2 --junc-bed: BED12 or 5-column intron BED, not GTF/GFF."""
    p = os.path.abspath(value)
    if not os.path.isfile(p):
        raise argparse.ArgumentTypeError('junction BED file not found: {}'.format(value))
    if re.search(r'\.(gtf|gff3?)(\.gz)?$', p, re.IGNORECASE):
        raise argparse.ArgumentTypeError(
            '{} looks like GTF/GFF; convert it first with: paftools.js gff2bed {} > anno.bed'.format(
                value, value))
    if not p.endswith('.gz'):
        with open(p) as f:
            for line in f:
                if not line.strip() or line.startswith(('#', 'track', 'browser')):
                    continue
                if len(line.rstrip('\n').split('\t')) < 5:
                    raise argparse.ArgumentTypeError(
                        '{} is not tab-separated BED with at least 5 columns'.format(value))
                break
    return p


def parse_args(argv):
    parser = argparse.ArgumentParser(
        description='Easy to use pipeline built for large-scale RNA-seq and Iso-Seq mapping '
                    'with a genome assembly')
    # Input: either an SRA metadata tsv (-i) or a directory of local files (-d)
    parser.add_argument('-i', '--input', dest='input', type=str, default=None,
                        help="A tsv file with a list of SRA runs' information (from an NCBI SRA metadata pull). "
                             "Runs with Platform PACBIO_SMRT are processed as Iso-Seq.")
    parser.add_argument('-d', '--fastq_dir', dest='fastq_dir', default=None,
                        help='Directory of local read files. Short reads: .fastq/.fq (optionally .gz). '
                             'With --platform PACBIO_SMRT: .bam, .fastq/.fq or .fasta/.fa (optionally .gz), '
                             'one file per sample. Use instead of -i.')
    parser.add_argument('-s', '--species', dest='species', default=None,
                        help='Scientific name, e.g. "Apis mellifera" or "Apis mellifera ligustica". Required with -d.')
    parser.add_argument('--platform', dest='platform', type=platform_type, default='ILLUMINA',
                        help='Sequencing platform for local files, e.g. ILLUMINA or PACBIO_SMRT '
                             '(case-insensitive; "PacBio" is accepted). Default: %(default)s')
    parser.add_argument('--model', dest='model', default='',
                        help='Instrument model for local short-read files, e.g. "Illumina HiSeq 2500" or '
                             '"Element AVITI". Selects the adapter set; if empty, adapters are detected with '
                             'BBMerge (paired) or taken from BBMap (single). Ignored for PACBIO_SMRT.')

    # Iso-Seq (PacBio) options
    iso = parser.add_argument_group(
        'Iso-Seq options (PACBIO_SMRT runs only)',
        'Used for local files with --platform PACBIO_SMRT and for PACBIO_SMRT rows in an SRA tsv. '
        'Reads are brought to FLNC where possible (ccs -> lima -> isoseq refine), then aligned '
        'with minimap2 -ax splice:hq.')
    iso.add_argument('--isoseq_stage', '--isoseq-stage', dest='isoseq_stage',
                     choices=ISOSEQ_STAGES, default='auto',
                     help='Processing stage of the PacBio input. "auto" detects it from the BAM header or '
                          'file name; set it when detection reports "unknown". Applies to every '
                          'PACBIO_SMRT run. Default: %(default)s')
    iso.add_argument('--isoseq_primers', '--isoseq-primers', dest='isoseq_primers',
                     type=primer_fasta_type, default=None, metavar='FASTA',
                     help='Iso-Seq cDNA primer FASTA (names ending in 5p/3p). Needed only for subreads, '
                          'HiFi/S-read or FL input; if omitted, a bundled set named in the BAM header '
                          'is used when available.')
    iso.add_argument('--require_polya', '--require-polya', dest='require_polya',
                     default=False, action='store_true',
                     help='pass --require-polya to isoseq refine (keep only reads with a poly(A) tail '
                          'of at least 20 bp). Off by default.')
    iso.add_argument('--junc_bed', '--junc-bed', dest='junc_bed', type=junc_bed_type, default=None,
                     metavar='BED',
                     help='Gene annotation in BED12 (or 5-column intron BED) to guide minimap2 splicing. '
                          'Convert GTF/GFF with: paftools.js gff2bed anno.gtf > anno.bed')

    # Local mode: one output set per sample instead of one merged set
    per_sample = parser.add_argument_group(
        'per-sample outputs (local mode only)',
        'By default all samples in -d are merged into one BAM. With these options each sample '
        '(e.g. each tissue) gets its own BAM, CSI, bigWig and BED in <outdir>/<name>/<sample>/.')
    per_sample.add_argument('--per_sample', dest='per_sample', default=False, action='store_true',
                            help='align each sample in -d separately and write a full output set for each')
    per_sample.add_argument('--sample', dest='samples', action='append', default=None,
                            type=sample_type, metavar='NAME',
                            help='process only this sample from -d (repeatable, e.g. '
                                 '--sample Zacosmia_maculata_Head). Implies --per_sample')

    parser.add_argument('-g', '--genome', dest='genome', help='A fasta file to align with.')
    parser.add_argument('-n', '--name', nargs='?',
                        default=datetime.datetime.now().strftime("%Y-%m-%d-%H-%M-%S"),
                        help='name of the output folder, if not specified, use the time of start')
    parser.add_argument('-o', '--outdir', dest='outdir', nargs='?', default='.',
                        help='directory of output folder at, if not specified, use current folder')
    parser.add_argument('-a', '--assembly', dest='assembly', default='AssemblyName',
                        help='The assembly name is used for naming output file.')
    parser.add_argument('-t', '--tempFile', dest='tempFile', default=False, action='store_true',
                        help='if specified, intermediate files are kept (SAM/BAM files, genome indexes, '
                             'and Iso-Seq ccs/lima/refine outputs)')
    parser.add_argument('-m', '--MaximumSRA', dest='MaximumSRA', type=int, default=10,
                        help='The maximum amount of the sra files downloaded from NCBI (SRA mode only). The default is 10')
    parser.add_argument('-T', '--threads_num', dest='threads_num', type=threads_type, default='auto',
                        help="Number of threads to use, or 'auto' to use all CPUs allocated to the job "
                             "(e.g. by Slurm --cpus-per-task). Values above the allocation are capped. "
                             "Default: %(default)s")
    parser.add_argument('-M', '--mem_gb', dest='mem_gb', type=mem_type, default='auto',
                        help="Memory available to the pipeline in GB, or 'auto' to use the job's "
                             "Slurm/cgroup memory limit. Java heaps (BBTools) are capped at 80%% of this. "
                             "Values above the limit are capped. Default: %(default)s")

    # Output naming: at most one of these may be given
    naming = parser.add_argument_group(
        'output file naming',
        'Use at most one of these options. Default: Genus_species[_subspecies] from the '
        'scientific name. Except with -R, the prefix is followed by '
        '_<assembly>_RNA-Seq-alignments_<date> for short reads or '
        '_<assembly>_Iso-seq-alignments_<date> for PacBio Iso-Seq. With --per_sample, the sample '
        'label (e.g. Head) is added after the prefix. In merged mode, a batch with both kinds of '
        'data writes the Iso-Seq set to an Iso-seq/ subfolder.')
    name_opts = naming.add_mutually_exclusive_group()
    name_opts.add_argument('-R', '--Run_prefix', dest='Run_prefix', default=False, action='store_true',
                           help='use the run/sample name as the whole output name '
                                '(the first run, or each sample with --per_sample)')
    name_opts.add_argument('--prefix', dest='prefix', type=prefix_type, default=None,
                           help='file name prefix for outputs, e.g. Apis_mellifera_ligustica')
    name_opts.add_argument('--input_prefix', dest='input_prefix', default=False, action='store_true',
                           help='derive the prefix from the input file names: the common leading '
                                'part of the sample names with -d, or the TSV file name with -i')

    args = parser.parse_args(argv)
    if bool(args.input) == bool(args.fastq_dir):
        parser.error('specify exactly one of -i/--input or -d/--fastq_dir')
    if args.fastq_dir and (not args.species or len(args.species.split()) < 2):
        parser.error('-d/--fastq_dir requires -s/--species "Genus species"')
    if not args.genome:
        parser.error('-g/--genome is required')
    # --sample implies --per_sample; both need local input
    if args.samples:
        args.samples = list(dict.fromkeys(args.samples))   # drop duplicates, keep order
        args.per_sample = True
    if args.per_sample and not args.fastq_dir:
        parser.error('--per_sample/--sample require -d/--fastq_dir')
    # Iso-Seq options do nothing for local short-read input; say so rather than silently ignore
    iso_given = (args.isoseq_stage != 'auto' or args.isoseq_primers
                 or args.require_polya or args.junc_bed)
    if args.fastq_dir and iso_given and args.platform not in LONG_READ_PLATFORMS:
        print('WARNING: Iso-Seq options are ignored because --platform is {} '
              '(use --platform PACBIO_SMRT for PacBio files)'.format(args.platform), file=sys.stderr)
    # -R / --prefix / --input_prefix conflicts are rejected by the mutually exclusive group
    return args
