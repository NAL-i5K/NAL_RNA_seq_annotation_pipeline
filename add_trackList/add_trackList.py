import argparse
import json
import os
import re
import shutil
import subprocess
import sys
from os import path
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from i5k_naming import (species_dir_type, parse_scientific_name, full_name,
                        resolve_species_dir, analyses_folder)

# Track categories and wording per data type
DATA_TYPES = {
    'rnaseq': {
        'name': 'RNA-Seq',
        'aligner': 'Hisat2',
        'bam_category': 'RNA-Seq/Mapped Reads',
        'bigwig_category': 'RNA-Seq/Coverage Plots',
        'bed_category': 'RNA-Seq/Splice junctions',
        'source_label': None,                 # Data source = run links only (unchanged)
    },
    'isoseq': {
        'name': 'Iso-Seq',
        'aligner': 'minimap2',
        'bam_category': 'Iso-Seq/Mapped Reads',
        'bigwig_category': 'Iso-Seq/Coverage Plots',
        'bed_category': 'Iso-Seq/Splice junctions',
        'source_label': 'PacBio Iso-Seq',     # shown before the run/sample list
    },
}
# SRA/ENA/DDBJ run accessions get links; local sample names are shown as plain text
SRA_RUN_RE = re.compile(r'^[SED]RR\d+$')
ANALYSIS_METHOD = 'https://github.com/NAL-i5K/NAL_RNA_seq_annotation_pipeline/'
SRA_PUBLICATION_STATUS = 'Analysis: NA; Source data: see individual SRA accessions'
LOCAL_PUBLICATION_STATUS = 'Analysis: NA; Source data: NA'
BAM_LEGEND = ('Dark red alignments: Mapped portion of read aligned to forward strand<br>'
              'Light red alignments: Spliced portion of read aligned to forward strand<br>'
              'Dark blue alignments: Mapped portion of read aligned to reverse strand<br>'
              'Light blue alignments: Spliced portion of read aligned to reverse strand<br>'
              'Red marking - deletion in the read relative to the reference<br>'
              'Green marking - insertion in the read relative to the reference<br>'
              'Yellow marking  - mismatch (hover over the mismatch to see what the snp is)')


def detect_data_type(bam_name, requested):
    """'rnaseq' or 'isoseq': from --data_type, else from the pipeline's file name."""
    if requested != 'auto':
        return requested, 'from --data_type'
    lower = bam_name.lower()
    if 'iso-seq-alignments' in lower:
        return 'isoseq', 'file name contains Iso-seq-alignments'
    if 'rna-seq-alignments' in lower:
        return 'rnaseq', 'file name contains RNA-Seq-alignments'
    print('WARNING: cannot tell RNA-Seq from Iso-Seq from "{}" (e.g. a -R run); assuming RNA-Seq. '
          'Use --data_type isoseq if this is Iso-Seq data.'.format(bam_name))
    return 'rnaseq', 'default'


def default_data_source(runs, dt):
    """Run links (SRA accessions) or plain sample names, with an optional data-type label."""
    items = ["<a href='https://www.ncbi.nlm.nih.gov/sra/?term={0}'>{0}</a>".format(r)
             if SRA_RUN_RE.match(r) else r for r in runs]
    text = ','.join(items)
    if dt['source_label']:
        text = '{}: {}'.format(dt['source_label'], text) if text else dt['source_label']
    return text


def default_publication_status(runs, data_type):
    """RNA-Seq keeps the original wording; Iso-Seq only points to SRA if all runs are accessions."""
    if data_type == 'rnaseq':
        return SRA_PUBLICATION_STATUS
    if runs and all(SRA_RUN_RE.match(r) for r in runs):
        return SRA_PUBLICATION_STATUS
    return LOCAL_PUBLICATION_STATUS


def run(cmd):
    """Run a JBrowse script and stop if it fails."""
    subprocess.run(cmd, check=True)


parser = argparse.ArgumentParser()
parser.add_argument("-op", "--output_path", required=True,
                    help="species data root, e.g. /app/data/other_species", type=str)
parser.add_argument("-j", "--jbrowse_path", help="path of jbrowse container on Scinet", type=str)
parser.add_argument("-bam", "--input_bam", required=True, help="bam file name", type=str)
parser.add_argument("-bigwig", "--input_bigwig", required=True, help="bigwig file name", type=str)
parser.add_argument("-csi", "--input_csi", required=True, help="indexed bam file name, csi format", type=str)
parser.add_argument("-bed", "--input_bed", required=True, help="junction bed file name", type=str)
parser.add_argument("-track", "--input_track", help="trackList.json file path", type=str)
parser.add_argument("-s", "--Source", required=True, help="Source.txt file name", type=str)
parser.add_argument("--species_dir", "-g", "--gggsss", dest="species_dir", type=species_dir_type,
                    default=None,
                    help="species directory under --output_path (default: existing legacy gggsss "
                         "directory if present, otherwise Genus_species[_subspecies])")
parser.add_argument("--prefix", type=species_dir_type, default=None,
                    help="file name prefix used by the pipeline (default: Genus_species[_subspecies]). "
                         "Use the same value given to the pipeline's --prefix.")
parser.add_argument("--data_type", choices=('auto', 'rnaseq', 'isoseq'), default='auto',
                    help="RNA-Seq or Iso-Seq tracks (default: detect from the file name; "
                         "set it for runs made with -R/--Run_prefix or renamed files)")
parser.add_argument("--data_source", default=None, metavar='TEXT',
                    help="text for the tracks' 'Data source' field, replacing the default built "
                         "from Source.txt. HTML links are allowed")
parser.add_argument("--publication_status", default=None, metavar='TEXT',
                    help="text for the tracks' 'Publication status' field")
parser.add_argument("--use_xs", action="store_true",
                    help="colour alignments by transcript strand from the XS tag (JBrowse useXS)")
parser.add_argument("--overwrite", action="store_true",
                    help="overwrite files that already exist in the analyses folder")
parser.add_argument("--dry_run", action="store_true",
                    help="print the resolved paths and metadata and exit without copying or editing anything")
args = parser.parse_args()
if not args.dry_run and not (args.jbrowse_path and args.input_track):
    parser.error('-j/--jbrowse_path and -track/--input_track are required unless --dry_run is given')

# get info from Source.txt
with open(args.Source) as f:
    scientific_name = f.readline().rstrip('\n')
    assembly_name = f.readline().rstrip('\n')
    date = f.readline().rstrip('\n')
    Submission = [line.rstrip('\n') for line in f if line.strip()]
print('Scientific name: {}'.format(scientific_name))
print('Assembly name: {}'.format(assembly_name))
print('Annotation files generated date: {}'.format(date))
print('Source: {}'.format(Submission))

# species directory: legacy gggsss if it already exists, otherwise full name
species_dir, reason = resolve_species_dir(args.output_path, scientific_name, args.species_dir)
folder_name = analyses_folder(species_dir)
species_root = path.join(args.output_path, species_dir, assembly_name)
new_dir_path = path.join(species_root, 'scaffold', 'analyses', folder_name)
print('Species directory: {} ({})'.format(species_dir, reason))
print('Analyses folder:   {}'.format(new_dir_path))

bam = os.path.basename(args.input_bam)
bigwig = os.path.basename(args.input_bigwig)
csi = os.path.basename(args.input_csi)
bed = os.path.basename(args.input_bed)
label = os.path.splitext(bam)[0]

data_type, type_reason = detect_data_type(bam, args.data_type)
dt = DATA_TYPES[data_type]
data_source = args.data_source if args.data_source is not None else default_data_source(Submission, dt)
publication_status = (args.publication_status if args.publication_status is not None
                      else default_publication_status(Submission, data_type))
print('Data type:          {} ({})'.format(dt['name'], type_reason))
print('Track labels:       {}, {}_coverage, {}_junctions'.format(label, label, label))
print('Categories:         {} | {} | {}'.format(dt['bam_category'], dt['bigwig_category'], dt['bed_category']))
print('Data source:        {}'.format(data_source))
print('Publication status: {}'.format(publication_status))

# warn if the input files were named with a different prefix
prefix = args.prefix or full_name(parse_scientific_name(scientific_name))
if not bam.startswith(prefix + '_'):
    print('WARNING: bam file "{}" does not start with "{}_"; check that --prefix matches the pipeline run'.format(bam, prefix))

if args.dry_run:
    print('Dry run: nothing copied, trackList.json not modified.')
    raise SystemExit(0)

# create the analyses folder (shared by all RNA-Seq and Iso-Seq datasets for this assembly)
os.makedirs(new_dir_path, exist_ok=True)

# cp files to the analyses folder, refusing to overwrite unless asked
print('copy annotation output files to scaffold/analyses folder ...')
copies = [(args.input_bam, bam), (args.input_bigwig, bigwig),
          (args.input_csi, csi), (args.input_bed, bed)]
existing = [name for _, name in copies if path.exists(path.join(new_dir_path, name))]
if existing and not args.overwrite:
    raise SystemExit('These files already exist in {}:\n  {}\nUse --overwrite to replace them.'.format(
        new_dir_path, '\n  '.join(existing)))
for src, name in copies:
    shutil.copyfile(src, path.join(new_dir_path, name))

# backup trackList in apollo directory
shutil.copyfile(args.input_track, args.input_track + '.bak')


def track_metadata(legend):
    return {"Analysis provider": "i5k Workspace@NAL",
            "Analysis method": ANALYSIS_METHOD,
            "Data source": data_source,
            "Publication status": publication_status,
            "Track legend": legend}


# add bam to trackList
print('add bam to trackList ...')
bam_config = {"csiUrlTemplate": path.join('analyses', folder_name, csi),
              "unsafePopup": True,
              "metadata": track_metadata(BAM_LEGEND),
              "type": "WebApollo/View/Track/DraggableAlignments"}
if data_type == 'isoseq':
    bam_config["cacheMismatches"] = True      # JBrowse speed-up for long-read tracks
if args.use_xs:
    bam_config["useXS"] = True
run(['singularity', 'exec', args.jbrowse_path, 'add-bam-track.pl',
     '-i', args.input_track, '-o', args.input_track,
     '--bam_url', path.join('analyses', folder_name, bam),
     '--label', label, '--category', dt['bam_category'],
     '--config', json.dumps(bam_config)])

# add bigwig to trackList
print('add bigwig to trackList ...')
bw_config = {"unsafePopup": True,
             "metadata": track_metadata(
                 'This track represents an X-Y plot of {} coverage.'.format(dt['name']))}
run(['singularity', 'exec', args.jbrowse_path, 'add-bw-track.pl',
     '-i', args.input_track, '-o', args.input_track,
     '--bw_url', path.join('analyses', folder_name, bigwig),
     '--label', label + '_coverage', '--plot', '--category', dt['bigwig_category'],
     '--pos_color', "#00BFFF", '--config', json.dumps(bw_config)])

# add junction reads to trackList
print('add junction reads to trackList ...')
junc_config = {"unsafePopup": True,
               "metadata": track_metadata(
                   'Junction reads generated by {} aligner and regtools. The number of alignments '
                   'supporting the junction read is listed in blue.'.format(dt['aligner'])),
               "category": dt['bed_category']}
run(['singularity', 'exec', args.jbrowse_path, 'flatfile-to-json.pl',
     '--bed', path.join(new_dir_path, bed),
     '--trackLabel', label + '_junctions',
     '--config', json.dumps(junc_config),
     '--out', path.join(species_root, 'jbrowse/data'),
     '--clientConfig', json.dumps({"description": "score"})])
print('Finished loading {} tracks for {}'.format(dt['name'], label))
