###############################
# Script for creating the base xml for the SSA commodity forecast analysis using
# the latest version of OpenMalariaUtilities available at:
# https://github.com/SwissTPH/r-openMalariaUtilities
#
# Varied components:
# - age structure
# - seasonality
# - vectors contribution to transmission
# - historical interventions (ITN, IRS, CM)
#
# Output: a standardized base .xml file containing @placeholders@ for the varied parameters.
# These placeholders will be populated with country_name-specific values.
#
###############################


# Load the necessary packages
#library(devtools)
library(openMalariaUtilities)
library(tidyverse)
library(omucompat)


#ITNcascades_path="/scicore/home/pothin/GROUP/OM_countrymodelling/Helpers/ITNcascades-main/RCT_validation"
#vectorParams = "/scicore/home/pothin/GROUP/OM_countrymodelling/Helpers/VectorControl_template"
# BenVecparams = "/scicore/home/pothin/GROUP/OM_BEN/Data/calibration/fitted_parameters_posteriormaxBEN.csv"
#
#
# parameters_GVI=read.csv("/scicore/home/pothin/bauzil0000/OM_project/helpers/VectorControl_template/fitted_parameters_posteriormax.csv")#benin specific analysis
#
parameters_GVI=read.csv("documentations/fitted_parameters_posteriormax_ITN_FULL.csv") |>
  as.data.frame() #benin specific analysis


# source(file.path(vectorParams,"helpfunctions_rct.R"))
source("codes/helpfunction_omu_gvi.R")
source("codes/helpfunctions_convert_cm.R")
# source(file.path(vectorParams, "get_activity_per_species.R") )#already in countrydat


##############
##############

create_baseList = function(expName = expName,
                           countryName = countryName,
                           sim_start = "1918-01-01",
                           versionnum = 44L) {
  
  
  # Basic xml skeleton
  baseList = list(
    # Mandatory
    expName = expName,
    # Mandatory
    OMVersion = versionnum,
    # Mandatory
    demography = list(),
    monitoring = list(),
    interventions = list(),
    healthSystem = list(),
    entomology = list(),
    # These are optional for OM
    # parasiteGenetics = list(),
    # pharmacology = list(),
    # diagnostics = list(),
    model = list()
  )
  
  ## Create demography
  baseList = defineDemography(
    baseList,
    name = countryName,
    popSize = "@pop@",
    maximumAgeYrs = 85,
    lowerbound = 0,
    poppercent = paste0("@people_per_", stringr::str_pad( c(1, seq(5, 85, by = 5)),2,pad="0"), "@"),
    upperbound = c(1, seq(5, 85, by = 5))
  )
  
  ## Create monitoring snippet
  baseList[["monitoring"]] = list(
    name = "Surveys",
    # Mandatory, different from OM schema
    startDate = sim_start,
    continuous = monitoringContinuousGen(period = 1,
                                         options = list(
                                           name = c("input EIR", "simulated EIR", "human infectiousness", "N_v0",
                                                    "immunity h", "immunity Y", "new infections",
                                                    "num transmitting humans", "ITN coverage", "GVI coverage", "alpha",
                                                    "P_B", "P_C*P_D"),
                                           value = c("true", "true", "true", "true", "true", "true", "true", "true",
                                                     "true", "true", "true", "false", "false")
                                         )
    ),
    SurveyOptions = monitoringSurveyOptionsGen(
      options = list(
        name = c("nHost", "nPatent", "nUncomp", "nSevere", "nDirDeaths",
                 "expectedDirectDeaths",
                 "inputEIR", "simulatedEIR","nTreatments1","nTreatments2","nTreatments3"),
        value = c("true", "true", "true", "true", "true",
                  "true",
                  "true", "true", "true", "true", "true")
      )
    ),
    # We are setting a survey on the 5th day of each month
    surveys = monitoringSurveyTimesGen(detectionLimit = 100, #RDT detection
                                       startDate = "2010-01-01", #sim_start
                                       endDate = "2030-01-01",
                                       interval = list(days = c(5), months = c(1:12), years = c(1999:2031)),
                                       simStart = sim_start),
    # surveyAgeGroupsGen will write thirdDimension table to cache, important for postprocessing
    ageGroup = surveyAgeGroupsGen(lowerbound = 0, upperbounds = c(2, 5, 10,100))#1, 2,5, 10,16, 100
  )
  
  # Mosquito species and contribution to transmission
  # We generically define the contribution of the three dominant species
  # and assign 0 for the settings where they do not occur
  # contrib = c("@conteir_arabiensis_indoor@", "@conteir_arabiensis_outdoor@",
  #             "@conteir_gambiaess_indoor@", "@conteir_gambiaess_outdoor@",
  #             "@conteir_funestussl_indoor@", "@conteir_funestussl_outdoor@")
  # mosqs = c("arabiensis_indoor", "arabiensis_outdoor",
  #           "gambiaess_indoor", "gambiaess_outdoor",
  #           "funestussl_indoor", "funestussl_outdoor")
  
  # which mosquitoes will be used ?
  mosqs  = c("funestussl_indoor1", "funestussl_indoor2", "funestussl_outdoor",
             "arabiensis_indoor1", "arabiensis_indoor2", "arabiensis_outdoor",
             "gambiaess_indoor1",  "gambiaess_indoor2",  "gambiaess_outdoor")
  
  # contrib: the relative contribution of each 'mosquito' to EIR
  contrib = c("@funestussl_indoor1@","@funestussl_indoor2@","@funestussl_outdoor@",
              "@arabiensis_indoor1@","@arabiensis_indoor2@","@arabiensis_outdoor@",
              "@gambiae_indoor1@","@gambiae_indoor2@","@gambiae_outdoor@" )
  
  # cbind( mosqs, contrib)
  
  
  
  
  ## Entomology section
  baseList = make_ento_compat(baseList = baseList, mosqs, contrib, EIR = "@EIR@",
                              seasonality = paste0("@", tolower(month.abb), "@"), ## NEED TO MATCH with
                              propInfected = .078, propInfectious = .021)
  
  
  
  
  # Begin interventions
  ########################################################################################################
  ## Definition section
  ########################################################################################################
  
  
  ## Define IRS snippets-------------------------------------------------
  baseList = define_IRS_compat(baseList = baseList, mosqs = mosqs,
                               component = "Actellic300CS")
  
  #not deployed after 2015
  # baseList = define_IRS_compat(baseList = baseList, mosqs = mosqs,
  #                              component = "Bendiocarb")
  
  
  # ## Define historical ITN with the define_ITN function (old parameterization)
  # baseList = define_ITN_compat(baseList = baseList, component = "histITN_resist",
  #                              mosqs = mosqs, hist = TRUE, resist = TRUE,
  #                              versionnum = versionnum)
  #
  # baseList = define_ITN_compat(baseList = baseList, component = "histITN_barrier",
  #                              mosqs = mosqs, hist = TRUE, resist = TRUE,
  #                              versionnum = versionnum)
  #
  # baseList = define_ITN_compat(baseList = baseList, component = "histPBO",
  #                              mosqs = mosqs, hist = TRUE,
  #                              resist = FALSE, versionnum = versionnum)
  
  ## Define historical ITNs with the GVI snippets(new parameterization)
  
  # 1 step: Define a dummy historical ITN in the baselist
  baseList <- define_ITN(
    baseList = baseList, component = "dummyITN", mosquitos = mosqs, historical = TRUE,
    resist = TRUE, halflife = 0, strong=FALSE
  )
  
  # 2 step: define your historical ITNs with the GVI function
  
  # 2a) step: define the vector bionomics to be used
  
  # exposure_in_bed=0.69
  # mosqs_exposures=c("arabiensis_indoor"=1, "arabiensis_outdoor"=0,
  #                   "gambiaess_indoor"=1, "gambiaess_outdoor"=0,
  #                   "funestussl_indoor"=1, "funestussl_outdoor"=0)
  
  
  # distrib_year=2019
  # distrib_month=1
  # # 2a) step: define the parameters for your Weibull function (half life and the shape parameter) to be used in both the historical and future GVI snippets
 
   halflife_pyrethroid=1.7 # Guanguenon et al. 2014 & Luc internship
  kappa_pyrethroid=1.49
  
  halflife_PBO=1.7 #permanet Djenontin et al. 2023
  kappa_PBO=1.63
  
  halflife_IG2=1.4  # Ngofor et al. 2024 & Luc internship
  kappa_IG2=1.26
  
  #from 2015 - 2023----always had resistance
  hist_ITN_Nguessan= extract_GVI_params(EHT="Nguessan",
                                        netType="Pyrethroid-only",
                                        halflife_functionalSurvival=1,
                                        kappa_functionalSurvival=kappa_pyrethroid,
                                        myname="hist_ITN_Nguessan", mosqs=mosqs,
                                        parameters_GVI=parameters_GVI,  insecticide_decay = F,
                                        decay = "step",
                                        active_categories = c("indoor1", "indoor2"))
  
  # post resistance vectorial capacity 75%
  hist_pyrethroid_agbevo= extract_GVI_params(EHT="Agbevo", #cote d'ivoire
                                             netType="Pyrethroid-only",
                                             halflife_functionalSurvival=1,
                                             kappa_functionalSurvival=kappa_pyrethroid,
                                             myname="hist_pyrethroid_agbevo", mosqs=mosqs,
                                             parameters_GVI=parameters_GVI,  insecticide_decay = F,
                                             decay = "step",
                                             active_categories = c("indoor1", "indoor2"))
  
  
  
  hist_PBO_agbevo= extract_GVI_params(EHT="Agbevo", #"Cove",
                                      netType="PermaNet 3.0",
                                      halflife_functionalSurvival=1,
                                      kappa_functionalSurvival=kappa_PBO,
                                      myname="hist_PBO_agbevo", mosqs=mosqs, insecticide_decay = F,
                                      parameters_GVI=parameters_GVI, active_categories = c("indoor1", "indoor2"))
  
  hist_IG2_agbevo = extract_GVI_params(EHT="Nguessan",
                                       netType="Interceptor G2",
                                       halflife_functionalSurvival=1,
                                       kappa_functionalSurvival=kappa_IG2,
                                       myname="hist_IG2_agbevo", mosqs=mosqs, insecticide_decay = F,
                                       parameters_GVI=parameters_GVI, active_categories = c("indoor1", "indoor2"))
  
  
  ## barrier nets -resistance-----------
  # HistITN_barrier= create_vectorInterventionParameters(deterrency = 0,
  #                                                  preprandial = 0.05, #"@preprandial@",
  #                                                  postprandial = 0,
  #                                                  kappa=kappa_pyrethroid,
  #                                                  L=halflife_pyrethroid,
  #                                                  myname = "HistITN_barrier",
  #                                                  mosqs = mosqs)
  #
  # futITN_barrier = create_vectorInterventionParameters(deterrency = 0,
  #                                                      preprandial = 0.05, #"@preprandial@",
  #                                                      postprandial = 0,
  #                                                      kappa=kappa_pyrethroid,
  #                                                      L=halflife_pyrethroid,
  #                                                      myname = "futITN_barrier",
  #                                                      mosqs = mosqs)
  
  # 2b) step: define the extract_GVI_params which helps you too etxract parameters for the specifc EHT
  ## Benin specific
  
  # historical ITNs resistance??
  #pre resistance - vectorial capacity 67%
  
  # hist_ITN_Nguessan= extract_GVI_params(EHT="Nguessan",
  #                                            netType="Pyrethroid-only",
  #                                            halflife_functionalSurvival=1,
  #                                            kappa_functionalSurvival=kappa_pyrethroid,
  #                                            myname="hist_ITN_Nguessan", mosqs=mosqs,
  #                                            parameters_GVI=parameters_GVI,  insecticide_decay = F,
  #                                            decay = "step",
  #                                            active_categories = c("indoor1", "indoor2"))
  #
  # # post resistance vectorial capacity 75%
  # hist_pyrethroid_agbevo= extract_GVI_params(EHT="Assenga, CI", #cote d'ivoire
  #                                              netType="Pyrethroid-only",
  #                                              halflife_functionalSurvival=1,
  #                                              kappa_functionalSurvival=kappa_pyrethroid,
  #                                              myname="hist_pyrethroid_agbevo", mosqs=mosqs,
  #                                              parameters_GVI=parameters_GVI,  insecticide_decay = F,
  #                                              decay = "step",
  #                                              active_categories = c("indoor1", "indoor2"))
  #
  #
  #
  # hist_PBO_agbevo= extract_GVI_params(EHT="Assenga, CI", #"Cove",
  #                                     netType="Olyset Plus",# "Permanet 3.0", #PBO_RG weaker PBO than permanet 3.0
  #                                     halflife_functionalSurvival=1,
  #                                     kappa_functionalSurvival=kappa_PBO,
  #                                     myname="hist_PBO_agbevo", mosqs=mosqs, insecticide_decay = F,
  #                                     parameters_GVI=parameters_GVI, active_categories = c("indoor1", "indoor2"))
  #
  # hist_IG2_agbevo = extract_GVI_params(EHT="Nguessan",
  #                                       netType="Interceptor G2",
  #                                       halflife_functionalSurvival=1,
  #                                       kappa_functionalSurvival=kappa_IG2,
  #                                       myname="hist_IG2_agbevo", mosqs=mosqs, insecticide_decay = F,
  #                                       parameters_GVI=parameters_GVI, active_categories = c("indoor1", "indoor2"))
  #
  #
  # # future ITNs IG2
  #
  # gvi_fut_pyrethroid_agbevo= extract_GVI_params(EHT="Nguessan",#weaker than CI assenga?
  #                                           netType="Pyrethroid-only",
  # #                                           EHT="Cove",
  # #                                            netType="Interceptor",
  #                                            halflife_functionalSurvival=halflife_pyrethroid,#1.7 ans
  #                                            kappa_functionalSurvival=kappa_pyrethroid,
  #                                            myname="fut_pyrethroid_agbevo", mosqs=mosqs,
  #                                            parameters_GVI=parameters_GVI, active_categories = c("indoor1", "indoor2"))
  #
  #
  #
  # gvi_fut_PBO_agbevo= extract_GVI_params(EHT="Assenga, CI",
  #                                      netType="Olyset Plus", #"Permanet 3.0", #PBO_RG weaker PBO than permanet 3.0
  #                                      halflife_functionalSurvival=halflife_PBO,
  #                                      kappa_functionalSurvival=kappa_PBO,
  #                                      myname="fut_PBO_agbevo", mosqs=mosqs,
  #                                      parameters_GVI=parameters_GVI, active_categories = c("indoor1", "indoor2"))
  #
  # gvi_fut_IG2_agbevo = extract_GVI_params(EHT="Nguessan", #"Cove", #missing halflife for BEN study
  #                                        netType="Interceptor G2",
  #                                        halflife_functionalSurvival=halflife_IG2,
  #                                        kappa_functionalSurvival=kappa_IG2,
  #                                        myname="fut_IG2_agbevo", mosqs=mosqs,
  #                                        parameters_GVI=parameters_GVI, active_categories = c("indoor1", "indoor2"))
  #
  
  ## Define future ITNs using the GVI snippet (new parameterization) -----------
  # https://git.scicore.unibas.ch/idm/countrymodelling/country-modelling-workflow-doc/-/wikis/Vector-control
  #
  list_GVI_snippets = list(hist_ITN_Nguessan,
                           hist_pyrethroid_agbevo,
                           hist_PBO_agbevo,
                           hist_IG2_agbevo)
  
  # list_GVI_snippets=append(list_GVI_snippets, gvi_fut_pyrethroid_agbevo)
  # list_GVI_snippets=append(list_GVI_snippets, gvi_fut_PBO_agbevo)
  # list_GVI_snippets=append(list_GVI_snippets, gvi_fut_IG2_agbevo)
  
  for(GVI_param in list_GVI_snippets){
    baseList= defineGVI_simple(baseList = baseList,
                               vectorInterventionParameters = GVI_param,
                               append = TRUE,
                               verbatim = TRUE,
                               hist = FALSE)
  }
  
  
  ## Define empty ITN/IRS   #### This is to have something when coverage is zero?? ------
  
  baseList <- define_nothing_compat(
    baseList = baseList, component = "nothing", mosqs = mosqs
  )
  
  ## Define SMC
  baseList <- define_treatSimple(baseList, component = "SMC",
                                 durationBlood = "28d")
  
  ## Define PMC
  baseList <- define_treatSimple(baseList, component = "PMC",
                                 durationBlood = "10d") #suggested 28d pilot project plus
  
  
  vaccineParameterization=list(RTSS=list(PEV=list(decay=list(
    L="223d",`function`="weibull", k="0.84"),
    efficacyB=list(value="10.0"),
    initialEfficacy=list(value="0.91"))
  ))
  
  
  #this defaults to a component id= "RTSSVaccine", same as in vaccineParametrization
  baseList <- defineVaccine(baseList, vaccineParameterization, verbatim=T)
  
  
  
  #####################################################################################################
  ## Deployment section-----------------------------------
  #####################################################################################################
  
  
  #######################
  ## Historical-------------------
  #######################
  
  # Historical IRS
  baseList = deployIT(baseList = baseList, component = "@hist_IRS_type_2007@",
                      coverage = "@hist_IRS_cov_2007@", dates="2015-11-05")
  
  baseList = deployIT(baseList = baseList, component = "@hist_IRS_type_2008@",
                      coverage = "@hist_IRS_cov_2008@", dates="2016-11-05")
  
  baseList = deployIT(baseList = baseList, component = "@hist_IRS_type_2009@",
                      coverage = "@hist_IRS_cov_2009@", dates="2017-11-05")
  
  
  
  # Historical ITN continuous distribution (pre 2020) -----------------------
  
  # list_histITN_snippets_id = list("hist_pyrethroid_Nguessan",
  #                                 "hist_pyrethroid_agbevo",
  #                                 "hist_PBO_agbevo",
  #                                 "hist_IG2_agbevo")
  
  
  historical_years <- 2005:2015
  
  # Loop through each year in the list
  for (year in historical_years) {
    
    # Convert the year to a string for use in component and coverage names
    year_str <- as.character(year)
    
    # Construct the component and coverage arguments dynamically
    component_name <- paste0("@hist_ITN_tpye_",year, "@")
    # coverage_name <- paste0("@hist_ITN_cov_", "@")
    
    # Determine y1/y2. NOTE: Your original 2017 call used y1=2016. I've corrected it to match the iteration year.
    # If you intended y1=2016 for 2017, you would need a more complex condition.
    # Based on the pattern, y1 and y2 should equal the current year (e.g., 2015, 2016, 2017).
    y_deploy <- year
    
    # Call the deploy_it_compat function
    baseList <- deploy_it_compat(
      baseList = baseList,
      component = paste0("@hist_ITN_type_",y_deploy, "@"),
      coverage = paste0("@hist_ITN_cov_", "@"),
      ## allowing for different hist coverage levels
      byyear = TRUE,
      ## annual deployments
      y1 = y_deploy, y2 = y_deploy, every = 1, interval = "year",
      m1 = 5, m2 = 5, d1 = 11, d2 = 11,
      #' Mosha 2022 Abstract, Findings
      #' https://www.thelancet.com/journals/lancet/article/PIIS0140-6736(21)02499-5/fulltext#sec1
      #' "LLINs were distributed among households between Jan 26 and Jan 28, 2019"
      SIMSTART = SIMSTART
    )
  }
  
  
  # now_itn 2023-2025
  # 2023 ITN campaign
  
  
  # fut_ITN to be checked
  # 2026 to 2030
  #' for(GVI_snippet_id in list_GVI_snippets_id){
  #'   baseList <- deploy_it_compat(
  #'     baseList = baseList, component = paste0(GVI_snippet_id, "_deterrency"),
  #'     coverage = paste0("@", GVI_snippet_id,"_cov@"),
  #'     ## allowing for different hist coverage levels
  #'     byyear = FALSE,
  #'     ##  annual deployments
  #'     y1 = 2026, y2 = 2035, every = 3, interval = "year",
  #'     m1 = 1, m2 = 1, d1 = 27, d2 = 27,
  #'     #' Mosha 2022 Abstract, Findings
  #'     #' https://www.thelancet.com/journals/lancet/article/PIIS0140-6736(21)02499-5/fulltext#sec1
  #'     #'"LLINs were distributed among households between Jan 26 and Jan 28, 2019"
  #'     SIMSTART = SIMSTART
  #'   )
  #'
  #'
  #'   # Append additional component
  #'   # Get index
  #'   idx <- extractList(baseList, value = paste0(GVI_snippet_id, "_deterrency"), onlyIndex = TRUE)
  #'   tmp <- c(baseList[[head(idx[[2]], -1)]][1:2],
  #'            list(component = list(id =  paste0(GVI_snippet_id, "_preprandial"))),
  #'            list(component = list(id = paste0(GVI_snippet_id, "_postprandial"))),
  #'            # list(component = list(id = "futITN")),
  #'            baseList[[head(idx[[2]], -1)]][3:length(baseList[[head(idx[[2]], -1)]])])
  #'   baseList[[head(idx[[2]], -1)]] <- tmp
  #' }
  
  
  
  ##historical SMC
  baseList <- deployIT(baseList, component = "SMC"
                       , minAge = 0.25
                       , maxAge = 5
                       , startDate = "2010-10-01", endDate = "2010-11-30"
                       , interval = "1 month"
                       , coverage = "@hist_SMC_cov_2010@")
  baseList <- deployIT(baseList, component = "SMC"
                       , minAge = 0.25
                       , maxAge = 5
                       , startDate = "2011-09-01", endDate = "2011-11-30"
                       , interval = "1 month"
                       , coverage = "@hist_SMC_cov_2011@")
 

  
#### HUMAN INTERVENTIONS STOP HERE
  
  # Importation
  baseList = define_importedInfections_compat(baseList = baseList, 10, time = 0)
  
  # Health system changes (we set the coverage of access to treatment, the effective coverage, each year) for past
  baseList = define_changeHS_compat(baseList = baseList, access = "eff_treat_cov_",
                                    y1 = 2000, y2 = 2015,
                                    use_at_symbol = TRUE,
                                    ## Default values
                                    pSelfTreatUncomplicated = 0.01821375,
                                    pSeekOfficialCareSevere = .48,
                                    SIMSTART = sim_start)
  
  # Write a "dummy" health system (the simulation will use the previously defined health system changes)
  baseList = write_healthsys_compat(baseList = baseList, access = 0)
  
  
  ## Specify seed and finish XML file
  baseList = write_end_compat(baseList = baseList,
                              seed = "@seed@", modelname = "base")
  
  return(baseList)
}

