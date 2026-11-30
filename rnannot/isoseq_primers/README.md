# Iso-Seq cDNA primer sets

Used by lima (`--isoseq`) and `isoseq refine`. Header names must end in `_5p` or `_3p`.
Do not rename `IsoSeq_v2_primers_12.fasta`: the pipeline matches it against the
`BarcodeFile=` field in PacBio BAM headers.

| File | Kit | Source | Retrieved |
|---|---|---|---|
| IsoSeq_v2_primers_12.fasta | Iso-Seq Express 2.0 / Kinnex (12-plex) | https://downloads.pacbcloud.com/public/dataset/Kinnex-full-length-RNA/REF-primers/IsoSeq_v2_primers_12.fasta | YYYY-MM-DD |
| IsoSeq_v1_NEB_Clontech_primers.fasta | Original (pre-MAS-Seq) Iso-Seq | Sequences from PacBio Iso-Seq CLI documentation; file name chosen locally | YYYY-MM-DD |
