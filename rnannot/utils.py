import hashlib
import os
from os import environ, path

# Tool versions. Defaults match the Dockerfile ARGs; override with
# environment variables so future upgrades only need a Dockerfile change.
TRIMMOMATIC_VERSION = environ.get('TRIMMOMATIC_VERSION', '0.39')
HISAT2_VERSION = environ.get('HISAT2_VERSION', '2.2.1')

# Bundled Iso-Seq cDNA primer sets live inside the package (committed to git),
# not in lib/ (third-party tools downloaded at build time).
_PACKAGE_DIR = path.abspath(path.dirname(__file__))
PRIMER_EXTS = ('.fasta', '.fa')


def get_lib_path():
    # RNANNOT_LIB lets the tools live outside the package directory if needed.
    return environ.get('RNANNOT_LIB', path.join(_PACKAGE_DIR, 'lib'))


def get_trimmomatic_jar_path():
    return path.join(get_lib_path(), 'Trimmomatic-' + TRIMMOMATIC_VERSION,
                     'trimmomatic-' + TRIMMOMATIC_VERSION + '.jar')


def get_fastqc_path():
    return path.join(get_lib_path(), 'FastQC', 'fastqc')


def get_trimmomatic_adapter_path(file_name):
    return path.join(get_lib_path(), 'Trimmomatic-' + TRIMMOMATIC_VERSION,
                     'adapters', file_name)


def get_bbmap_adapter_path():
    return path.join(get_lib_path(), 'bbmap', 'resources', 'adapters.fa')


def get_hisat2_command_path(cmd):
    return path.join(get_lib_path(), 'hisat2-' + HISAT2_VERSION, cmd)


def get_bbmap_command_path(cmd):
    return path.join(get_lib_path(), 'bbmap', cmd)


def get_picard_jar_path():
    return path.join(get_lib_path(), 'picard.jar')


def get_bam_to_bigwig_path():
    # Unmodified script from the NAL-i5K/bam_to_bigwig repo, cloned into lib/
    return path.join(get_lib_path(), 'bam_to_bigwig', 'bam_to_bigwig.py')


def get_regtools_path():
    return path.join(get_lib_path(), 'regtools', 'build', 'regtools')


# ---------------------------------------------------------------------------
# Iso-Seq primer sets
# ---------------------------------------------------------------------------
def get_isoseq_primer_dir():
    # RNANNOT_ISOSEQ_PRIMERS lets a site keep extra primer sets elsewhere.
    return environ.get('RNANNOT_ISOSEQ_PRIMERS',
                       path.join(_PACKAGE_DIR, 'data', 'isoseq_primers'))


def list_isoseq_primer_sets():
    """File names of the bundled primer FASTAs (empty list if the folder is missing)."""
    d = get_isoseq_primer_dir()
    if not path.isdir(d):
        return []
    return sorted(f for f in os.listdir(d)
                  if f.lower().endswith(PRIMER_EXTS) and path.isfile(path.join(d, f)))


def get_isoseq_primer_path(name):
    """Bundled primer FASTA matching this file name, or None.

    Only the base name is used, so a full path from a BAM header
    (e.g. .../IsoSeq_v2_primers_12.fasta) works. Exact match first,
    then case-insensitive.
    """
    if not name:
        return None
    base = path.basename(name.strip())
    d = get_isoseq_primer_dir()
    exact = path.join(d, base)
    if path.isfile(exact):
        return exact
    for f in list_isoseq_primer_sets():
        if f.lower() == base.lower():
            return path.join(d, f)
    return None


def get_isoseq_primer_by_hash(md5_hex):
    """Bundled primer FASTA whose MD5 equals a BAM header's BarcodeHash, or None.

    Catches renamed copies of a standard primer file. The hash is over the exact
    file bytes, so a copy with different line endings will not match.
    """
    if not md5_hex:
        return None
    md5_hex = md5_hex.strip().lower()
    d = get_isoseq_primer_dir()
    for f in list_isoseq_primer_sets():
        p = path.join(d, f)
        with open(p, 'rb') as fh:
            if hashlib.md5(fh.read()).hexdigest() == md5_hex:
                return p
    return None
