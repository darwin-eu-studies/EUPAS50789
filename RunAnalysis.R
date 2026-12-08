# Copyright 2026 European Medicines Agency
#
# This software is developed by the DARWIN EU Coordination Centre
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.
#
# This study code contains unmodified open source dependencies.

# create logger
log_file <- paste0(output_folder, "/log.txt")
logger <- create.logger()
logfile(logger) <- log_file
level(logger) <- "INFO"

# if SIDIAP filter cdm$drug_exposure
if (db_name == "SIDIAP") {
  info(logger, "FILTER DRUG EXPOSURE TABLE")
  cdm$drug_exposure <- cdm$drug_exposure %>%
    filter(drug_type_concept_id == 32839) %>%
    compute()
}

# generate table names
info(logger, "GENERATE TABLE NAMES")
indication_table_name <- paste0(stem_table, "_indication")
general_conditions_table_name <- paste0(stem_table, "_general_conditions")
medications_table_name <- paste0(stem_table, "_medications")

# instantiate necessary cohorts
## generate indication cohorts
info(logger, "INSTANTIATE INDICATION COHORTS")
indicationCohorts <- readCohortSet(
  path = here("InstantiateCohorts", "IndicationCohorts")
)
cdm <- generateCohortSet(
  cdm = cdm,
  cohortSet = indicationCohorts,
  cohortTableName = indication_table_name,
  overwrite = TRUE
)

## generate general conditions cohort
info(logger, "INSTANTIATE GENERAL CONDITION COHORTS")
generalConditionsCohorts <- readCohortSet(
  path = here("InstantiateCohorts", "TableCharacteristics", "GeneralConditions")
)
cdm <- generateCohortSet(
  cdm = cdm,
  cohortSet = generalConditionsCohorts,
  cohortTableName = general_conditions_table_name,
  overwrite = TRUE
)

# Population level DUS
info(logger, "GENERATE POPULATION LEVEL DUS COHORTS")
cdm$dus_pop_level <- generateDrugUtilisationCohort(
  cdm = cdm,
  ingredientConceptId = NULL,
  conceptSetPath = here("InstantiateCohorts", "PopulationDUSConceptSets"),
  studyStartDate = NULL,
  studyEndDate = NULL,
  summariseMode = "FirstEra",
  daysPriorHistory = NULL,
  gapEra = 30,
  imputeDuration = "eliminate",
  durationRange = c(1, NA)
)
populationLevelAttrition <- attr(cdm$dus_pop_level, "attrition")
conceptSets <- attr(cdm$dus_pop_level, "cohortSet")

info(logger, "GENERATE DENOMINATOR COHORTS")
cdm$denominator <- generateDenominatorCohortSet(
  cdm = cdm,
  startDate = as.Date("2010-01-01"),
  endDate = as.Date("2022-12-31"),
  ageGroup = list(
    c(12, 55), c(12, 14), c(15, 19), c(20, 24), c(25, 29), c(30, 34), c(35, 39),
    c(40, 44), c(45, 49), c(50, 54), c(55, 55)
  ),
  sex = "Female",
  daysPriorHistory = 365
)

info(logger, "ESTIMATE INCIDENCE")
inc <- estimateIncidence(
  cdm = cdm,
  denominatorTable = "denominator",
  outcomeTable = "dus_pop_level",
  outcomeCohortId = conceptSets$cohortId,
  outcomeCohortName = conceptSets$cohortName,
  interval = "years",
  repeatedEvents = FALSE,
  outcomeWashout = 365,
  completeDatabaseIntervals = TRUE,
  minCellCount = minimum_counts
)

info(logger, "ESTIMATE PERIOD PREVALENCE")
prev_period <- estimatePeriodPrevalence(
  cdm = cdm,
  denominatorTable = "denominator",
  outcomeTable = "dus_pop_level",
  outcomeCohortId = conceptSets$cohortId, 
  outcomeCohortName = conceptSets$cohortName,
  interval = "years",
  completeDatabaseIntervals = TRUE,
  fullContribution = FALSE,
  minCellCount = 5
)

# Patient level DUS
info(logger, "GENERATE PATIENT LEVEL DUS COHORTS")
cdm$dus_pat_level <- generateDrugUtilisationCohort(
  cdm = cdm,
  ingredientConceptId = NULL,
  conceptSetPath = here("InstantiateCohorts", "PatientDUSConceptSets"),
  studyStartDate = as.Date("2010-01-01"),
  studyEndDate = NULL,
  summariseMode = "FirstEra",
  daysPriorHistory = 365,
  gapEra = 30, 
  priorUseWashout = 365,
  imputeDuration = "eliminate",
  durationRange = c(1, NA)
)
patientLevelAttrition <- attr(cdm$dus_pat_level, "attrition")

## subset drug exposure
info(logger, "SUBSET DRUG EXPOSURE")
cdm$drug_exposure <- cdm$drug_exposure %>%
  inner_join(
    cdm$dus_pat_level %>% select("person_id" = "subject_id") %>% distinct(), 
    by = "person_id"
  ) %>%
  compute()

## generate medications cohort
info(logger, "INSTANTIATE MEDICATIONS COHORTS")
cdm[[medications_table_name]] <- generateDrugUtilisationCohort(
  cdm = cdm,
  ingredientConceptId = NULL,
  conceptSetPath = here("InstantiateCohorts", "TableCharacteristics", "MedicationsConceptSet"),
  studyStartDate = NULL,
  studyEndDate = NULL,
  summariseMode = "AllEras",
  daysPriorHistory = NULL,
  gapEra = 30,
  imputeDuration = "eliminate",
  durationRange = c(1, NA)
)
medicationsCohorts <- attr(cdm[[medications_table_name]], "cohortSet")

info(logger, "GET INDICATIONS")
indicationList <- getIndication(
  cdm = cdm,
  targetCohortName = "dus_pat_level",
  targetCohortDefinitionIds = NULL,
  indicationCohortName = indication_table_name,
  indicationDefinitionSet = indicationCohorts,
  indicationGap = c(0, 7, 30, NA),
  unknownIndicationTables = c("condition_occurrence", "observation")
)

info(logger, "GET STRATIFICATION")
cdm$strata <- getStratification(
  cdm = cdm,
  targetCohortName = "dus_pat_level",
  targetCohortId = NULL,
  sex = "Female",
  ageGroup = list(
    c(12, 55), c(12, 14), c(15, 19), c(20, 24), c(25, 29), c(30, 34), c(35, 39),
    c(40, 44), c(45, 49), c(50, 54), c(55, 55)
  ),
  indexYearGroup = list(
    c(2010, 2022), 2010, 2011, 2012, 2013, 2014, 2015, 2016, 2017, 2018, 2019, 
    2020, 2021, 2022
  ),
  indicationTable = indicationList,
  oneStrata = TRUE
)
stratification <- attr(cdm$strata, "cohortSet")

info(logger, "GET DOSE INFORMATION")
cdm$dose_table <- getDoseInformation(
  cdm = cdm,
  dusCohortName = "strata",
  conceptSetPath = here("InstantiateCohorts", "PatientDUSConceptSets"),
  ingredientConceptId = 745466,
  gapEra = 30,
  eraJoinMode = "Previous",
  overlapMode = "Previous",
  sameIndexMode = "Sum", 
  imputeDuration = "eliminate",
  imputeDailyDose = "eliminate",
  durationRange = c(1, NA),
  dailyDoseRange = c(0, NA)
)

info(logger, "SUMMARISE DOSE INDICATION TABLE")
variables <- colnames(cdm$dose_table)[-c(1:4)]
doseIndicationSummary <- summariseDoseIndicationTable(
  cdm = cdm,
  strataCohortName = "strata",
  doseTableName = "dose_table",
  indicationList = indicationList,
  estimates = c("min", "max", "q25", "q75", "median", "mean", "std"),
  variables = variables,
  minimumCellCounts = minimum_counts
)

info(logger, "OBTAIN LARGE SCALE CHARACTERIZATION")
lsc <- largeScaleCharacterization(
  cdm = cdm,
  targetCohortName = "strata",
  minimumCellCount = minimum_counts
)

info(logger, "OBTAIN TABLE CHARACTERISTICS")
tableCharacteristics <- getTableOne(
  cdm = cdm,
  targetCohortName = "strata",
  targetCohortId = NULL,
  ageGroups = list(
    c(12, 14), c(15, 19), c(20, 24), c(25, 29), c(30, 34), c(35, 39), c(40, 44),
    c(45, 49), c(50, 54), c(55, 55)
  ),
  windowVisitOcurrence = c(-365, 0),
  conditionsTableName = general_conditions_table_name,
  conditionsSet = generalConditionsCohorts,
  conditionsWindow = c(NA, 0),
  medicationsTableName = medications_table_name,
  medicationsSet = medicationsCohorts,
  medicationsWindow = c(-365, 0),
  minimumCellCount = minimum_counts
)

## Write DUS results and zip them
info(logger, "GATHERING RESULTS")
study_results <- gatherIncidencePrevalenceResults(
  cdm = cdm,
  resultList = list(inc, prev_period),
  databaseName = db_name
)
study_results <- c(
  study_results,
  list(
    patient_level_attrition = patientLevelAttrition %>% mutate(db_name = db_name),
    population_level_attrition = populationLevelAttrition %>% mutate(db_name = db_name),
    stratification = stratification %>% mutate(db_name = db_name),
    dose_indication_summary = doseIndicationSummary %>% mutate(db_name = db_name),
    large_scale_characterization = lsc$characterization %>% mutate(db_name = db_name),
    large_scale_denominator = lsc$denominator %>% mutate(db_name = db_name),
    large_scale_tempporal_windows = lsc$temporalWindows %>% mutate(db_name = db_name),
    table_characteristics = tableCharacteristics %>% mutate(db_name = db_name)
  )
)

info(logger, "WRITING CSV FILES")
lapply(names(study_results), function(x) {
  result <- study_results[[x]]
  utils::write.csv(
    result, file = paste0(output_folder, "/", x, ".csv"), row.names = FALSE
  )
})
info(logger, "ZIPPING RESULTS")
zip(
  zipfile = file.path(paste0(output_folder, "/C1_002_ValporateDUS_", db_name, "_v1.zip")),
  files = list.files(output_folder, full.names = TRUE)
)
