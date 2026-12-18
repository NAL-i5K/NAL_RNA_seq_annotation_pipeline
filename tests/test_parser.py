import os, tempfile, unittest
from rnannot.parser import parse_args

BASE = ['-d', '.', '-s', 'Apis mellifera', '-g', 'g.fa']

def write(text, suffix):
    f = tempfile.NamedTemporaryFile('w', suffix=suffix, delete=False)
    f.write(text); f.close()
    return f.name

class TestIsoSeqOptions(unittest.TestCase):
    def test_platform_normalized(self):
        self.assertEqual(parse_args(BASE + ['--platform', 'pacbio']).platform, 'PACBIO_SMRT')
        self.assertEqual(parse_args(BASE + ['--platform', 'illumina']).platform, 'ILLUMINA')

    def test_defaults(self):
        a = parse_args(BASE)
        self.assertEqual((a.isoseq_stage, a.isoseq_primers, a.require_polya, a.junc_bed),
                         ('auto', None, False, None))

    def test_stage_both_spellings(self):
        self.assertEqual(parse_args(BASE + ['--isoseq_stage', 'flnc']).isoseq_stage, 'flnc')
        self.assertEqual(parse_args(BASE + ['--isoseq-stage', 'hifi']).isoseq_stage, 'hifi')

    def test_bad_stage(self):
        with self.assertRaises(SystemExit):
            parse_args(BASE + ['--isoseq_stage', 'raw'])

    def test_primers_ok(self):
        p = write('>NEB_5p\nGCAATG\n>NEB_Clontech_3p\nGTACTC\n', '.fasta')
        self.assertEqual(parse_args(BASE + ['--isoseq_primers', p]).isoseq_primers, os.path.abspath(p))

    def test_primers_missing_3p(self):
        p = write('>NEB_5p\nGCAATG\nIsoSeqX_3p\nGTACTC\n', '.fasta')   # header without '>'
        with self.assertRaises(SystemExit):
            parse_args(BASE + ['--isoseq_primers', p])

    def test_junc_bed_rejects_gtf(self):
        g = write('chr1\tx\texon\t1\t10\t.\t+\t.\tgene_id "a";\n', '.gtf')
        with self.assertRaises(SystemExit):
            parse_args(BASE + ['--junc_bed', g])
