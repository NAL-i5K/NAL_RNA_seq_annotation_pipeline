from setuptools import setup, find_packages

setup(
    name='rnannot',
    version='2026.11.30',            # keep in sync with RELEASE_VERSION in the Dockerfile
    python_requires='>=3.10',
    install_requires=['pysam'],      # add 'six' back only if the scripts import it
    packages=find_packages(include=['rnannot', 'rnannot.*'],
                           exclude=['rnannot.lib', 'rnannot.lib.*']),
    scripts=['rnannot/RNAseq_annotate.py', 'rnannot/download_sra_metadata.py'],
    package_data={'rnannot': ['data/isoseq_primers/*.fasta',
                              'data/isoseq_primers/README.md']},
    author='Amanda Cooksey',
    author_email='amanda.cooksey@usda.gov',
    license='Public Domain',
    keywords='RNA-Seq annotation bioinformatics',
    url='https://github.com/NAL-i5K/NAL_RNA_seq_annotation_pipeline',
)
