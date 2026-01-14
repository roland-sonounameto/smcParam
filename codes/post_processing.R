library(openMalariaUtilities)
library(OMAddons)
library(omuslurm)

library(ggplot2)
library(dplyr)
library(tidyr)
library(RSQLite)

today_date <- gsub(x=lubridate::today()-7,pattern = "-", replacement = "_")
experiment_name = paste0("RCT_Tine_et_al",today_date)
loadExperiment(file.path(experiment_name))
listCache()

# Extracting results from the database:
db_file = file.path(paste0(experiment_name,"/results/",experiment_name,".sqlite"))
# Open database connection:
conn = DBI::dbConnect(RSQLite::SQLite(), db_file)
# Extract the results table, this should have the same name as provided to slurmPrepareResults
all_simul = dbReadTable(conn, name="om_results")
# always disconnect from the database
DBI::dbDisconnect(conn)

# Merging with the scenario data frame
scens = readRDS(file.path(getCache("cacheDir"), "scenarios.rds"))
scens$scenario_id = scens$ID



all_simul_merged = merge(all_simul, scens, by = c("scenario_id"))


all_simul_merged$month = lubridate::month(as.Date(all_simul_merged$date))
all_simul_merged$year = lubridate::year(as.Date(all_simul_merged$date))
