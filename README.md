# Temporal validation of vaccination and stunting predictions in Nigeria

This release accompanies “Does pooling historical surveys improve prediction in a later survey? A temporal validation study of zero-dose vaccination and stunting in Nigeria”. The evaluation period is the 2024 Nigeria Demographic and Health Survey. The development surveys are 1990, 2003, 2008, 2013 and 2018.

## Reproduce the manuscript figures from aggregate files

Extract Additional file 2 into a directory such as aggregate. Extract this code archive into its own directory. From the code directory, run the command below. R's standard graphics packages are sufficient for this step. Each figure is written as a vector PDF and a PNG.

    Rscript plot_transport_figures.R /absolute/path/to/aggregate /absolute/path/to/figures

## Prepare the licensed survey data

Request the Nigeria survey recodes from the DHS Program at https://dhsprogram.com/data/available-datasets.cfm. The input_files.csv manifest names every required SPSS file and field. Put the unzipped files under one data directory. The reader searches recursively by case-insensitive filename and requires one copy of each named file. Respondent records and predictions are excluded from the release. Keep local analysis data and intermediate results in an access-controlled directory.

Use R with data.table, haven, tidyselect, ggplot2, gbm, glmnet and knitr installed. Additional file 2 includes the software session information from the original analysis. From the extracted code directory, run this command to prepare the cohorts and print the endpoint counts without fitting models.

    DHS_DATA_DIR=/absolute/path/to/survey_files Rscript run.R --prepare-only

Expected cohort counts are 24,086 for vaccination and 45,417 for stunting. Both totals include all six survey rounds.

## Run the full analysis

    DHS_DATA_DIR=/absolute/path/to/survey_files TRANSPORT_WORK_DIR=/absolute/path/to/private_work ML_PROFILE=full ML_CORES=3 Rscript run.R

The full profile performs rolling historical selection, estimates all model comparisons, and uses 1,000 evaluation resamples and 200 training refits for the primary comparison. Settings, survey preparation, model fitting, checkpointing, reporting and analysis entry points are organised in separate R files loaded by run.R. Results are written under the fingerprinted run directory printed on completion. Use its output/full/transport directory as the input to the figure command for a new run. A change in data, code or profile creates a separate working path. The optional integration profile reduces the tuning and resampling burden for software checks. Manuscript results are from the full profile.

The 2008 grouping used for the historical refit is zone by residence. The published survey design stratified by state and residence. This release preserves the historical refit specification reported in the manuscript. The primary fixed-prediction contrast uses the 2024 evaluation survey alone. The code generates analysis outputs. Additional file 2 also includes administrative records from the original run. Additional files 4 and 5 preserve aggregate resampling distributions, which can be read with readRDS and linked by target identifiers to the matching metric interval CSV.
