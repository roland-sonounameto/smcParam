
#Export country dat 

dat <- readxl::read_xlsx('data/dat_Tine_et_al.xlsx')



### contribution of vector to eir ----------
#vector aboundance data - commodities
vec = read_csv(
  "documentations/vector_abundance.csv"
) %>%
  filter(Name_0 == "Senegal")


# contribution of vector to eir ----------
# https://pmc.ncbi.nlm.nih.gov/articles/PMC9864170/#sec3-insects-14-00052
# with no info i kept with the assumptions as previouslys
#
reweight_species_contributions = function(
    prop_raw = c(
      "prop_funestus" = NA,
      "prop_gambiae" = NA,
      "prop_arabiensis" = NA
    ),
    sporozoite_rates = c(
      "sporozoite_rate_funestus" = 0.235,
      "sporozoite_rate_gambiae" = 0.114,
      "sporozoite_rate_arabiensis" = 0.049
    )
) {
  if (round(sum(prop_raw), 1) != 1) {
    stop("the raw proportions don't sum up to 1")
  }
  contri_funestus = prop_raw["prop_funestus"] *
    sporozoite_rates["sporozoite_rate_funestus"]
  contri_gambiae = prop_raw["prop_gambiae"] *
    sporozoite_rates["sporozoite_rate_gambiae"]
  contri_arabiensis = prop_raw["prop_arabiensis"] *
    sporozoite_rates["sporozoite_rate_arabiensis"]
  
  tot = contri_funestus + contri_gambiae + contri_arabiensis
  return(c(
    "prop_funestus" = contri_funestus / tot,
    "prop_gambiae" = contri_gambiae / tot,
    "prop_arabiensis" = contri_arabiensis / tot
  ))
}

results_list <- lapply(1:nrow(vec), function(i) {
  proportions_row <- vec[i, c("fun_prop", "gam_prop", "ara_prop")]
  names(proportions_row) <- c(
    "prop_funestus",
    "prop_gambiae",
    "prop_arabiensis"
  )
  reweight_species_contributions(prop_raw = proportions_row)
})

(vec$Name_1)

results_df <- do.call(rbind, results_list)
results_df = as.data.frame(results_df) %>%
  unnest(
    cols = c(
      prop_funestus.prop_funestus,
      prop_gambiae.prop_gambiae,
      prop_arabiensis.prop_arabiensis
    )
  )

## susceptibility ---
source(
  "documentations/get_activity_per_species.R"
)

all_activity = split_complex_mean(activity_pat_new)
activity_gambiae = all_activity$gambiae
activity_funestus = all_activity$funestus
activity_arabiensis = all_activity$arabiensis

get_indoor1_indoor2 = function(activity, mosquito_species) {
  ent_params = def_vector_params(mosquito_species = mosquito_species)
  exposure_vector = get_in_out_exp(
    vec_p = ent_params,
    activity_cycles = activity
  )
  
  indoor1 = min(
    exposure_vector$Exposure_Indoor_whileinbed,
    exposure_vector$indoor_resting
  )
  indoor2 = max(
    exposure_vector$Exposure_Indoor_whileinbed,
    exposure_vector$indoor_resting
  ) -
    min(
      exposure_vector$Exposure_Indoor_whileinbed,
      exposure_vector$indoor_resting
    )
  outdoor = 1 - indoor2 - indoor1
  
  which_min = ifelse(
    exposure_vector$Exposure_Indoor_whileinbed <=
      exposure_vector$indoor_resting,
    "in bed",
    "indoor biting"
  )
  
  return(list(
    "exp_vector" = c(
      "indoor1" = indoor1,
      "indoor2" = indoor2,
      "outdoor" = outdoor
    ),
    which_is_indoor1 = which_min
  ))
}


exposure_gambiae = get_indoor1_indoor2(
  activity = activity_gambiae,
  mosquito_species = "Anopheles gambiae"
)
exposure_funestus = get_indoor1_indoor2(
  activity = activity_funestus,
  mosquito_species = "Anopheles funestus"
)
exposure_arabiensis = get_indoor1_indoor2(
  activity = activity_arabiensis,
  mosquito_species = "Anopheles arabiensis"
)


funestussl_indoor1 = results_df$prop_funestus.prop_funestus *
  exposure_funestus$exp_vector["indoor1"]
funestussl_indoor2 = results_df$prop_funestus.prop_funestus *
  exposure_funestus$exp_vector["indoor2"]
funestussl_outdoor = results_df$prop_funestus.prop_funestus *
  exposure_funestus$exp_vector["outdoor"]

gambiae_indoor1 = results_df$prop_gambiae.prop_gambiae *
  exposure_gambiae$exp_vector["indoor1"]
gambiae_indoor2 = results_df$prop_gambiae.prop_gambiae *
  exposure_gambiae$exp_vector["indoor2"]
gambiae_outdoor = results_df$prop_gambiae.prop_gambiae *
  exposure_gambiae$exp_vector["outdoor"]

arabiensis_indoor1 = results_df$prop_arabiensis.prop_arabiensis *
  exposure_arabiensis$exp_vector["indoor1"]
arabiensis_indoor2 = results_df$prop_arabiensis.prop_arabiensis *
  exposure_arabiensis$exp_vector["indoor2"]
arabiensis_outdoor = results_df$prop_arabiensis.prop_arabiensis *
  exposure_arabiensis$exp_vector["outdoor"]

vec$Name_1[vec$Name_1 == "Atakora"] = "Atacora"

vect_conteir = tibble(
  funestussl_indoor1,
  funestussl_indoor2,
  funestussl_outdoor,
  arabiensis_indoor1,
  arabiensis_indoor2,
  arabiensis_outdoor,
  gambiae_indoor1,
  gambiae_indoor2,
  gambiae_outdoor
) %>%
  cbind(Admin1 = vec$Name_1)


vect_conteir_Kolda <- vect_conteir %>% 
                                   filter(Admin1 == 'Kolda')


# List of columns to transfer
cols_to_transfer <- c("funestussl_indoor1", "funestussl_indoor2", "funestussl_outdoor",
                      "arabiensis_indoor1", "arabiensis_indoor2", "arabiensis_outdoor",
                      "gambiae_indoor1", "gambiae_indoor2", "gambiae_outdoor")

# Match rows by admin1
matched_rows <- match(dat$admin1, vect_conteir_Kolda$Admin1)

# Fill columns for rows that have matches
for (col in cols_to_transfer) {
  dat[!is.na(matched_rows), col] <- vect_conteir_Kolda[matched_rows[!is.na(matched_rows)], col]
}



write.table(dat, file = 'countryDat_Tine_et_al.csv', 
            sep = ",", dec = ".", row.names = FALSE)
