rm(list=ls())

library(openMalariaUtilities)
library(omuslurm)
library(OMAddons)
library(omucompat)
library(ggplot2)
library(AnophelesModel)
library(tidyverse)

# dont but a / at the end of Analysis
# GROUP = "/scicore/home/pothin/GROUP"
# gitscripts = file.path(GROUP, "OM_BEN/gitRepo/om-benin/Workflow_24_XX/calibration")
# root_dir_path <- "/scicore/home/pothin/GROUP/OM_BEN/workflow_24_XX"

today_date <- gsub(x=lubridate::today(),pattern = "-", replacement = "_")


expName <- paste0("RCT_Tine_et_al",today_date)

countrydat = read.delim('raw_data/countryDat_Tine_et_al.csv', dec = '.', sep = ';')
integer_cols <- sapply(countrydat, is.integer)
countrydat[integer_cols] <- lapply(countrydat[integer_cols], as.numeric)

# Alternative tidyverse approach
library(dplyr)
countrydat <- countrydat %>% 
  mutate(across(where(is.integer), as.numeric))
# countrydat = paramsdat |>
#   mutate(
#     across(
#       .cols = all_of(paste0("hist_ITN_cov_", 2010:2019)),
#       .fns = ~ hist_ITN_type_b2019,
#       # Corrected: Use \d{4} to extract the 4 digits (the year)
#       .names = "hist_ITN_type_{str_extract(.col, '\\\\d{4}')}"
#     ),
#     
#     across(.cols = all_of(paste0("hist_ITN_cov_", 2020:2022)),
#            .fns = ~ hist_ITN_type_2020,
#            .names = "hist_ITN_type_{str_extract(.col, '\\\\d{4}')}"
#     ),
#     hist_vaccine_type="RTSS"
#   )

# write_csv(countrydat, file.path(datadir, paste0( "Data/calibration/final_InputCountrydat", temps, ".csv") ) )

setupDirs(experimentName = expName, replace = TRUE)

setupOM()

source('codes/create_Base_XML.R')



# Initialize cache and create the base xml file
baseList_country = create_baseList(expName = expName,
                                   countryName = "Senegal",
                                   sim_start = "2000-01-01",
                                   versionnum = 44L)

createBaseXml(baseList_country,replace = TRUE)



##-- creating the experiment
full           = list()
full$seed      = 1:1
full$admin1   = unique(countrydat$admin1)
full$pop       = 5000L
full$EIR = c(seq(12,250,5))  #start from 5 


scens = expand.grid(full)
nrow(scens)

scens = scens %>%
  left_join(countrydat, by=c("admin1")) #|>
# distinct(hist_ITN_type_2023, .keep_all = T)
nrow(scens)

getCache("placeholders") %in% colnames(scens)
getCache("placeholders")[!(getCache("placeholders") %in% colnames(scens))]


# colnames(scens)
resuldir <- file.path(expName, "results")
dir.create(resuldir, recursive = T)


anyNA(scens)

print(paste(nrow(scens), "scenarios created for", expName))

test = F

testsize =10

n_cores =10


if(test){
  
  #testing ----
  #td_scens <- scens
  td_scens <- scens |> sample_n(testsize)
  paste("finalising scenario for a test of ", 
        print(paste(nrow(td_scens), "scenarios created for", expName)))
  
  
  td_scens <- finalizeScenarios(td_scens)
  
  # ---------
  
  # Store the scenarios in the cache folder
  storeScenarios(td_scens)
  
}else{
  
  td_scens <- scens
  td_scens <- finalizeScenarios(td_scens  )
  
  
  print(paste(  paste("finalizing ", nrow(td_scens), "scenarios created for", expName)))
  
  # ---------
  
  # Store the scenarios in the cache folder
  storeScenarios(td_scens)
  nrow(td_scens)
}



# Generate scenarios------------------------
#####################################
# Validate the xml
#####################################
if (validateXML(xmlfile = getCache(x = "baseXml"),
                schema = file.path(getCache(x = "experimentDir"), "/scenario_44.xsd"),
                scenarios = td_scens)) {
  print ("XML definition is valid.")
}

# scens = readRDS("BEN_CORR_full2025_01_14/cache/scenarios.rds")
## SLURM-------------



# OpenMalariaFile = "/scicore/home/pothin/GROUP/openmalaria_container/om_run_command"#test local
OpenMalariaFile= "D:/Scripts/openMalaria-windows/openMalaria.exe"

test = T
if(test){
  
  setupScenarios(scenarios = td_scens, ncores = n_cores)#local
  
  runSimulations(cmd =OpenMalariaFile,
                 scenarios = td_scens, ncores = n_cores)
  ## Post-processing
  age_groups_of_interest <- c("0-5","2-10", "0-100")
  variables_of_interest <- c("scenario_id","age_group",
                             "nUncomp", "nHost", "nSevere", "nPatent",
                             "incidenceRate","prevalenceRate",
                             "date", "date_aggregation"
                             )
  
  runResults(expDir = getCache("experimentDir"),
             # results loc
             dbDir = resuldir,
             # specifying the database name:
             dbName = expName,
             resultsName = "om_results",
             # specifying the columns to include in the results table:
             resultsCols = variables_of_interest,
             # specifying the function to use for aggregating results:
             aggrFun = CalcEpiOutputs,
             # and its aggregation types (by available age groups and time):
             aggrFunArgs = list(aggregateByAgeGroup = age_groups_of_interest,
                                aggregateByDate = "year"),
             nCPU = n_cores, verbose = TRUE)
  
}else{
  
  print(paste("creating scenario locally", "using", n_cores, "cores"))
  
  setupScenarios(scenarios = td_scens, ncores = n_cores)#local
  
  #
  #   runSimulations(cmd =OpenMalariaFile,
  #                  scenarios = td_scens, ncores = n_cores)
  # slurmPrepareScenarios(expName,
  #                       scenarios = td_scens ,
  #                       memCPU = "1GB",
  #                       bSize = 250,
  #                       nCPU = 10,
  #                       qos = "30min",
  #                       time = "00:30:00",
  #                       rModule = "R/4.4.1-foss-2023b")
  
  
  
  slurmPrepareSimulations(expName,
                          scenarios = td_scens,
                          memCPU = "2GB",
                          rModule = "R/4.4.1-foss-2023b",
                          nCPU = 10,
                          omModule = "OpenMalaria/44.0-intel-compilers-2023.1.0",
                          bSize = 250,
                          qos = "6hours", #"6hours" "1week"
                          time = "05:50:00")
  
  
  
  age_groups_of_interest <- c("0-5","2-10", "0-100")
  variables_of_interest <- c("PR","nUncomp", "nHost", "nSevere","incidence",
                             "scenario_id",
                             "date", "date_aggregation",
                             "age_group")
  
  
  
  # forward sim
  variables_of_interest <- c("scenario_id",
                             "date", "date_aggregation",
                             "age_group",
                             "incidenceRate", "prevalenceRate",
                             "nUncomp", "nHost", "nPatent",
                             "nSevere", "nDirDeaths",
                             "expectedDirectDeaths",
                             "nTreatments1", "nTreatments2", "nTreatments3",
                             "nMDAs", "totalInfs", "nInfect"
  )
  
  #
  # length(variables_of_interest)
  #
  slurmPrepareResults(
    expDir = getCache("experimentDir"),
    dbDir = resuldir,
    dbName = expName,
    rModule = "R/4.4.1-foss-2023b",
    resultsName = "om_results",
    resultsCols = variables_of_interest,
    aggrFun = CalcEpiOutputs,
    aggrFunArgs = list(
      indicators = variables_of_interest,
      aggregateByAgeGroup = age_groups_of_interest,
      aggregateByDate = "month"
    ),
    ntasks = 1,
    mem = "80G",# "80G",
    nCPU = 32,
    time =  "03:55:00",
    strategy = "batch",
    qos = "6hours",
    indexOn = NULL
  ) # 6hours
  
  
}

