# Peptide Profile Explorer

An interactive project for comparing peptide profiles across bacterial
fermentation groups. The example uses published fermented camel-milk data.

## Data

The example data are Supplementary Table S1 from Asim et al. (2026):
https://doi.org/10.3168/jds.2026-28766

Supplementary data:
https://doi.org/10.5281/zenodo.20358152

Create a data/raw/ folder in the main project folder. Download S1 and place it there with the name:
Supplementary Table S1.xlsx

## Requirements

- Python 3.13.17
- R 4.5.3
- Bash
- Python packages listed in requirements.txt
- R packages: shiny 1.13.0 and readxl 1.6.0

Install the Python packages from the project folder:

python -m pip install -r requirements.txt

In R, install the R packages if needed:

install.packages(c("shiny", "readxl"))

## How to run the example analysis

From the main project folder, run:

bash scripts/run_pipeline.sh

This runs the Python preparation script followed by the R analysis.

## How to open the app

After running the example analysis, open the project in RStudio.
In the R Console, run:

shiny::runApp(shiny::shinyAppFile("app_upload.R"))

The app shows the example data or accepts a compatible .xlsx file.

For an uploaded file, include a Peptide column and sample intensity
columns named like Intensity LB_1 and Intensity LB_2. The group name
comes before the final underscore.

## Outputs

The analysis saves tables in results/tables/ and figures in
results/figures/. The app displays counts, mean lengths, PCA,
overlap, and exploratory statistical comparisons. It can also
download the peptide overlap details as a CSV file.

## Interpretation and limitations

A peptide is considered measured in a group when its intensity is
greater than zero in at least one sample from that group.

Peptide forms with the same sequence are combined. Zero intensity
does not prove biological absence. The example has three samples per
group. The statistical tests are exploratory, assume independent
samples, and use approximate p-values. PCA is exploratory.

The full S1 table is used without a Qvalue filter. The study reports
an identification FDR of 1%, while some values in the S1 Qvalue
column exceed 0.01; the reason for this difference is not resolved.
## Upload template

examples/peptide_template.xlsx is a small synthetic example showing
the required upload format. It is only for testing the app.

The Bash pipeline currently runs the published S1 example. The Shiny
app also accepts compatible uploaded Excel files with other group names.

The PCA and statistical views require sufficient sample data. The
synthetic template has only two samples per group, so the app will
not run the statistical tests for it.
## Published peptide evidence lookup

The app compares measured peptide sequences with the small reference
list in references/peptide_evidence.csv. It reports exact sequence
matches, the activity studied, experimental context, and source.

A match is a link to published evidence, not proof that the uploaded
sample has the same biological activity. No match means only that
the sequence was not found in this limited reference list.

Some reference entries were selected after reviewing the sheep-kefir
test dataset, so that dataset is not an independent assessment of
the reference list's coverage.
## Validation

The example pipeline and Shiny app were run from a fresh GitHub copy
on the same computer, using the packages already installed.

The app's upload, sample summaries, overlap, and evidence lookup were
checked with a small synthetic dataset and an adapted published
sheep-kefir peptide dataset.

Sheep-kefir study:
https://doi.org/10.3390/foods12152974

Original peptide data:
https://www.ebi.ac.uk/pride/archive/projects/PXD044067
## AI use and human contribution

ChatGPT helped draft and explain code, suggest workflow steps,
identify sources, and troubleshoot errors. I chose the project
direction and features, organized the files, ran the scripts,
examined the results, and tested the app and pipeline.

I checked the example data, a synthetic upload, an adapted published
dataset, and a fresh GitHub copy on the same computer.