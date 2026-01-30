############################
# Script which performs the calibration step using the new
# function from the omuaddons package
#
# 30.11.2021
# monica.golumbeanu@unibas.ch

# BB: This version was adapted for the calibration of Angola as part of late 2023 analysis
# Adapted from "03_calibrate_admin2.R" used for calibration for TZA
# Fit simulation to MAP prevalence estimates, at admin-2 level
############################
rm(list=ls())




gc()


# Load packages
library(sf)
library(tidyverse)
library(openMalariaUtilities)
library(OMAddons)
library(RSQLite)
library(data.table)


#### For testing the calibration:
country_iso = "SEN"

today_date= format( today()-2, "%Y_%m_%d")
# today_date = "2025_11_25"

expName = paste0("RCT_Tine_et_al",today_date)

# countryfolder = "/scicore/home/pothin/GROUP/OM_BEN"
# 
# root_dir_path = file.path(countryfolder, "workflow_24_XX", expName)
# data = file.path(countryfolder, "Data")
# 
# 
# results = file.path(root_dir_path, paste0("results") )
# dir.create(results)


# Load the scenario specifications (countryDat file) and the country data

#countryDat_file = file.path("/scicore/home/pothin/GROUP/OM_BEN/Data/calibration/country_updated2025_11_11.csv")
countryDat = read.delim('raw_data/countryDat_Tine_et_al.csv', dec = '.', sep = ';')
integer_cols <- sapply(countryDat, is.integer)
countryDat[integer_cols] <- lapply(countryDat[integer_cols], as.numeric)


db_experiment = file.path(expName, 'results', paste0(expName, ".sqlite"))
scens_experiment = readRDS(file.path(expName, "cache/scenarios.rds"))

gc()

# ben_shp = sf::read_sf("/scicore/home/pothin/GROUP/OM_BEN/Data/shapefile/Admin2/Admin2.shp")
# ben_shp$Admin2 |> unique() |> sort()

# countryDat = read_csv(countryDat_file)

countryDat$setting = str_to_lower(countryDat$admin2)

# Read the results table from the database:
# open database connection:
conn = DBI::dbConnect(RSQLite::SQLite(), db_experiment)
# extract the results table, this should have the same name as provided to slurmPrepareResults
all_simul = dbReadTable(conn, "om_results")
# always disconnect from the database
DBI::dbDisconnect(conn)
gc()


# Merge the processed results with the scenario metadata
setDT(scens_experiment)
setDT(all_simul)

scens_experiment[, scenario_id := ID]

all_simul_merged <- merge(all_simul, scens_experiment, by = "scenario_id")

rm(all_simul)
gc()


all_simul_merged[, `:=`(
  year      = as.numeric(format(as.Date(date), format = "%Y")),
  setting   = str_to_lower(admin1),
  sub       = tolower(admin2),
  EIR       = as.numeric(EIR),
  EIR_num   = as.numeric(EIR),
  PR        = as.numeric(prevalenceRate),
  age       = age_group
)]

# Run the calibration # --------

#
# all_fitDat = read_csv(file.path(data, "calibration/2025-benin-fitdat_2to10_0to5_GB_package.csv")) |>
#   mutate(setting = tolower(Admin1) ) |>
#   select(1,2,8,10,15:18) |>
#   pivot_longer(cols=c(4:7) ) |>
#   group_by(across(1:5) ) |>
#   summarise(value=mean(value),
#             age = "0-5",
#             year = min(year)) |>
#   pivot_wider(names_from = name, values_from = value) |>
#   rename(PR_obs = pfpr_u5,
#          PfPR_LCI = lci_u5 ,
#          PfPR_UCI = uci_u5,
#          sd = sd2) |>
#   mutate(sub = tolower(Admin2))
#
#
# unique(all_fitDat$setting)[!unique(all_fitDat$setting) %in% unique(all_simul_merged$setting)]
# unique(all_simul_merged$setting)[!unique(all_simul_merged$setting) %in% unique(all_fitDat$setting)]
#
#
# unique(all_fitDat$sub)[!unique(all_fitDat$sub) %in% unique(all_simul_merged$sub)]
# unique(all_simul_merged$sub)[!unique(all_simul_merged$sub) %in% unique(all_fitDat$sub)]
#


# spelling_corrections <- list(
#   # Format: "incorrect_spelling" = "correct_spelling"
#   "kobli" = "cobly",
#   "pehonko" = "pehunco",
#   "toukountouna" = "toucountouna",
#   "kopargo" = "copargo",
#   "houeyogbe" = "houehogbe",
#   "adjara" = "adjarra",
#   "seme" = "seme-kpodji",
#   "za-kpota" = "zakpota",
#   "zangnanado" = "zagnanado",
#   "zogbodome" = "zogbodomey"
# )
# 
# standardize_spelling <- function(data, column_name, corrections_map) {
#   # Create a copy to avoid modifying original data
#   data_corrected <- data
#   
#   # Apply corrections
#   for (old_spelling in names(corrections_map)) {
#     data_corrected[[column_name]][data_corrected[[column_name]] == old_spelling] <- corrections_map[[old_spelling]]
#   }
#   
#   return(data_corrected)
# }
# # #
# # all_fitDat_td = standardize_spelling(all_fitDat,"sub",spelling_corrections )
# all_simul_merged_td = standardize_spelling(all_simul_merged, "sub", spelling_corrections)

#save merge sqlite ------
# write_csv(all_fitDat_td, file.path(data, "calibration/fitdat_td_GBDJuly242025.csv"))
# write_rds(all_simul_merged_td, file.path(results, "all_merged_simul_td.rds"))

# all_simul_merged_td=read_rds( file.path(results, "all_merged_simul_td.rds"))



all_fitDat = read_csv("raw_data/velingara_pfpr_2010_2024.csv")

all_fitDat <- all_fitDat %>% 
           mutate(
             PR_obs    = pfpr_mean/100,
             PfPR_LCI     = pfpr_min/100,
             PfPR_UCI     = pfpr_max/100,
             pfpr_median  = pfpr_median/100,
             std      = pfpr_sd/100,
             setting      = region,
             sub          = location,
             age          = '2-10'
             
           ) %>% 
           mutate(sub = ifelse(sub == "Velingara", "velingara", sub), 
                  setting = ifelse(sub == "Kolda", "kolda", sub)) 

all_simul_merged <- all_simul_merged %>% 
                                     filter(
                                       age_group == '2-10'
                                     )


### --------
# unique(all_fitDat$setting)[!unique(all_fitDat$setting) %in% unique(all_simul_merged_td$setting)]
# unique(all_simul_merged_td$setting)[!unique(all_simul_merged_td$setting) %in% unique(all_fitDat$setting)]

gc()



calibration_spec = list(cols_observed = "PR_obs",
                        cols_simulated = "PR")

calibration_spec$cols_observed <- all_fitDat$PR_obs; calibration_spec$cols_simulated<- all_simul_merged$PR



lambda = 1
select_subset = 0.7

gc()
all_simul_merged$age = all_simul_merged$age_group
all_simul_merged$setting = all_simul_merged$admin1
all_simul_merged$sub = all_simul_merged$admin2

cali_output = calibrate_country(simul_df = all_simul_merged |>
                                  filter(age=='2-10',
                                         year == unique(all_fitDat$year)),
                                data_to_fit =all_fitDat ,
                                calibration_spec = calibration_spec,
                                confidence = 0.95, lambda = lambda,
                                select_subset = select_subset,
                                llk_type = "gaussian",
                                min_EIRnb_to_keep = 10,
                                min_possible_EIR = 1,
                                max_possible_EIR = 300,
                                lower_threshold = 1,
                                # lower_threshold2 =7,
                                upper_threshold = 150,
                                upper_threshold2 = 200,
                                inside_window = T)



  gc()


quadratic_fit <- cali_output$quadratic_fit
best_EIRs_ci <- cali_output$best_EIRs_ci

gc()

# BB: save selected simulations
select_sim <- all_simul_merged|>
  rename("EIR_sim" = EIR) |>
  left_join(best_EIRs_ci)  |>
  filter(EIR_sim == EIR )

select_sim_lci <- all_simul_merged|>
  rename("EIR_sim" = EIR) |>
  left_join(best_EIRs_ci) |>
  filter(EIR_sim == EIR_lci)

select_sim_uci <- all_simul_merged|>
  rename("EIR_sim" = EIR) |>
  left_join(best_EIRs_ci) |>
  filter(EIR_sim == EIR_uci)

all_selected = rbind(select_sim,select_sim_lci,select_sim_uci) %>%
  mutate(source_fit = paste0("Map_GBD_packagejune2024"))

tryCatch(
  fwrite(all_selected,
         file.path(results,paste0("selected_sim_subset_",
                                  select_subset,"_years_2015-2022.csv")) )
)

gc()

tryCatch(
  fwrite(quadratic_fit, file.path(results, paste0("cali_output_quadratic_fit_subset_",select_subset
                                                  ,"_2015-2022.csv")))
)
gc()

tryCatch(
  fwrite(best_EIRs_ci, file.path(results, paste0("cali_best_EIRs_ci_subset_",
                                                 select_subset,"_years_2015-2022.csv")) )
)


### visualisation -------------


gc()

# all_selected |>
#   select(Admin1,sub, prevalenceRate, seed, year, EIR_uci, EIR_lci, EIRmle_mean) |>
#   pivot_longer(cols = c(3:4,6:8)) |>
#   group_by(Admin1, sub,name,year) |>
#   summarise(value = mean(value, na.rm = T)) |>
# pivot_wider() ->tmp
#
#
#
#   ggplot()+
#     geom_line(data =   tmp |> filter(year>2014, year<2025),
#               aes(year, prevalenceRate ))+
#     geom_point(data =   tmp |> filter(year>2014, year<2025),
#               aes(year, prevalenceRate ))+
#     geom_line(data =all_fitDat|> filter(year>2014, year<2025),
#               aes(year, PR_obs), col="red")+
#     geom_errorbar(data =all_fitDat|> filter(year>2014, year<2025),
#                   aes(ymin = PfPR_LCI, ymax = PfPR_UCI, x=year),col="red")+
#   facet_wrap(Admin1~sub)

