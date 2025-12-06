# Codes for simulation function run
# This was used to run code on HPC
# Runned for both enriched and un-enriched population

rm(list=ls())
library(tidyverse)
library(dplyr)
library(survival)
library(mmrm)
library(emmeans)
library(insight)
# Conditional power function (Pokok and Mehta modified code for sim)

load("~/FTD_Simulation/Output/transitionMatrices.RData")
source("~/FTD_Simulation/All_Functions.R")

# enrich by age
# Not enriched of ageenrollment>18
ageenrollment <- ageenrollment[ageenrollment>=44]

# simulation function
sim <- function(sample_size=60,
                nasymp = 30,
                pgs.5=.209,
                pgs1=.581,
                pgs1.5=0,
                pgs2=.209,
                #(probability Sum should be 1)
                treatment_effects=c(0,0,0,0,0) ,
                asym_treat_effect = 0, # proportion of hazard reduction
                gseffect = 0, # gs specific effect .2 mean 20% extra redction in .5 than 1 in treated
                missing_percentage_gs0 = 0.05, # % missing in pre-symp
                missing_percentage_gs.5=.05,
                missing_percentage_gs1=.05,
                missing_percentage_gs1.5 = 0,
                missing_percentage_gs2= .05,
                sbinc = 2) {
  #Data generation
  sim_data <- dgm_mmrm(
    sample_size = sample_size,
    nasymp = nasymp,
    pgs.5 = pgs.5,
    pgs1 = pgs1,
    pgs1.5 = pgs1.5,
    pgs2 = pgs2,
    treatment_effects = treatment_effects,
    asym_treat_effect = asym_treat_effect,
    missing_percentage_gs0 =  missing_percentage_gs0,
    missing_percentage_gs.5 = missing_percentage_gs.5,
    missing_percentage_gs1 = missing_percentage_gs1,
    missing_percentage_gs1.5 = missing_percentage_gs1.5,
    missing_percentage_gs2 = missing_percentage_gs2)

  sim_out <- bind_rows(
  bind_cols(mmrm_fit(data = sim_data$finaldata),
            tte_fit(tte_dat(data = sim_data$finaldata, sbinc = sbinc)),
            subgroup = "Com" ),
  bind_cols(mmrm_fit(data = sim_data$final_with_missing),
            tte_fit(tte_dat(data = sim_data$final_with_missing, sbinc = sbinc)),
            subgroup = "Com" ),
  bind_cols(mmrm_fit(data = sim_data$finaldata %>% filter(gs>0)),
            tte_fit(tte_dat(data = sim_data$finaldata, sbinc = sbinc) %>% filter(gs>0)),
            subgroup = "Symp" ),
  bind_cols(mmrm_fit(data = sim_data$final_with_missing %>% filter(gs>0)),
            tte_fit(tte_dat(data = sim_data$final_with_missing, sbinc = sbinc) %>%
            filter(gs>0)), subgroup = "Symp" ),
  bind_cols(mmrm_fit(data = sim_data$finaldata %>% filter(gs==0)),
            tte_fit(tte_dat(data = sim_data$finaldata, sbinc = sbinc) %>%
                                    filter(gs==0)), subgroup = "Pre"),
  bind_cols(mmrm_fit(data = sim_data$final_with_missing %>% filter(gs==0)),
            tte_fit(tte_dat(data = sim_data$final_with_missing, sbinc = sbinc) %>%
                                      filter(gs==0)), subgroup = "Pre")
  )

  return(sim_out)
}



effect_vectors <- list( # effects across time, the last entry of the vectors
  # are the percent reduction in hazard for pre-symptomatic
  c(0, 0, 0, 0, 0, 0,0),
  c(0, 0, 0, 0.3, 0.3, .4, 0),
  c(0, 0, 0, .28, .28, .45, .07),
  c(0, 0, 0, .26, .26, .5, .14),
  c(0, 0, 0, 0.22, 0.22, .6, .28),
  c(0, 0, 0, 0.4, 0.4, .5, 0),
  c(0, 0, 0, 0.38, 0.38, .55, 0.07),
  c(0, 0, 0, 0.36, 0.36, .6, .14),
  c(0, 0, 0, 0.32, 0.32, .7, .28),
  c(0, 0, 0, 0.5, 0.5, .6, 0),
  c(0, 0, 0, 0.48, 0.48, .65, .07),
  c(0, 0, 0, 0.46, 0.46, .7, .14),
  c(0, 0, 0, 0.42, 0.42, .8, .28)

)
sim.grid <- expand.grid(effect = c(1:13),
                        t0 = NA,
                        t1 = NA,
                        t2 = NA,
                        t3 = NA,
                        t4 = NA,
                        asym_treat_effect = NA,
                        gseffect=NA,
                        sample_size = c(80, 90, 120),
                        #nasymppercent = c(0.2, 0.33, .5, .66),
                        nasymppercent = c(1, 1.33, 1.5, 1.66),
                        pgs.5 = 1/3,
                        pgs1 = 2/3,
                        pgs1.5 = 0,
                        pgs2 = 0,
                        missing_percentage_gs0 = 0.05,
                        missing_percentage_gs.5 = 0.05,
                        missing_percentage_gs1 = .10,
                        missing_percentage_gs1.5 = 0,
                        missing_percentage_gs2 = 0,
                        sbinc = c(2, 3, 4)) %>%
  mutate(nasymp = round(sample_size*nasymppercent, 0)) %>%
  rowwise() %>%
  mutate(
    t0 = effect_vectors[[effect]][1],
    t1 = effect_vectors[[effect]][2],
    t2 = effect_vectors[[effect]][3],
    t3 = effect_vectors[[effect]][4],
    t4 = effect_vectors[[effect]][5],
    asym_treat_effect = effect_vectors[[effect]][6],
    gseffect = effect_vectors[[effect]][7]
  ) %>%
  ungroup()

# Parallel processing function

source("~/FTD_Simulation/goparallel.R")
goparallel(ncores = 64)
start_time <- Sys.time()
#### Run Parallel processing
parallel::clusterExport(cl = cl,
                        varlist = c("asymtimetoevent",
                                    "dgm_mmrm",
                                    "disease_onset",
                                    "glf",
                                    "inverse_glf",
                                    "introduce_missing",
                                    "mmrm_fit",
                                    "tte_dat",
                                    "tte_fit",
                                    "sim",
                                    "simulate_event", #generate subsequent transitions
                                    "sim.grid",
                                    "ageenrollment",
                                    "p12", "p18", "p24", "p6"))

parallel::clusterEvalQ(cl = cl,
                       expr = {
                         require(mmrm)
                         require(emmeans)
                         require(insight)
                         require(msm)
                         require(survival)
                         require(survminer)
                         } )

sim_FTD_output2<-
  bind_rows( #future_map_dfr under purrr and furrr lib
  parallel::parApply(
  cl = cl,
  X = matrix(1:nrow(sim.grid)),#
  MARGIN = 1,
  FUN = function(x) {
bind_rows(
  lapply(1:400, function(y) {
        bind_cols(
          sim(sample_size = sim.grid$sample_size[x],
              nasymp = sim.grid$nasymp[x],
              pgs.5 = sim.grid$pgs.5[x],
              pgs1 = sim.grid$pgs1[x],
              pgs1.5 = sim.grid$pgs1.5[x],
              pgs2 = sim.grid$pgs2[x], #(probability Sum should be 1)
              treatment_effects = c(sim.grid$t0[x], sim.grid$t1[x],
                                    sim.grid$t2[x], sim.grid$t3[x],
                                    sim.grid$t4[x]),
              asym_treat_effect = sim.grid$asym_treat_effect[x],
              gseffect = sim.grid$gseffect[x],
              missing_percentage_gs0 =  sim.grid$missing_percentage_gs0[x],
              missing_percentage_gs.5 = sim.grid$missing_percentage_gs.5[x],
              missing_percentage_gs1 = sim.grid$missing_percentage_gs1[x],
              missing_percentage_gs1.5 = sim.grid$missing_percentage_gs1.5[x],
              missing_percentage_gs2 = sim.grid$missing_percentage_gs2[x],
              sbinc = sim.grid$sbinc[x]),
          sim.grid[x,]
        )
    })
)
  }
))

end_time <- Sys.time()
runtime <- (end_time - start_time) # in hours
#sim_FTD_output3 <- rbind(sim_FTD_output1, sim_FTD_output2)
save.image("~/FTD_Simulation/Output/sim_FTD_output1_082125.RData")



