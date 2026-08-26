# load required packages, set sampler behaviour, set sum to zero contrasts for ANOVA design ---
library(rstan)
library(bayesplot)
library(tidyverse)
library(magrittr)
library(readxl)
library(patchwork)
options(mc.cores = parallel::detectCores(), contrasts = c("contr.sum", "contr.poly"))
rstan_options(auto_write = TRUE)
source("ppc_theme.R")

# import data ---
# published differences between CS and PreCS dipper entries in an 
# occasion setting task
#
# available at https://osf.io/e4ufx/overview
morestrous <- read_excel("head_entries.xlsx") %>%
  select(-c(Date, Box)) %>%
  mutate(cPhase = if_else(Phase == "di", "MD", if_else(Phase == "met", "MD", if_else(Phase == "M", "M", "PE"))),
         across(.cols = c(Phase, Dose, Subject, Sex, cPhase, Cycle), .fns = as_factor)) %>%
  rename("DS" = "Elev", "CS" = "FirstCS", "PR" = "PreCS", "LM" = "Total Activity") %>%
  filter(Subject != "1170" & Subject != "1176")

# function for sampling, ~ (1|Subject) in the stan files for ANOVA design compound symmetry
fit_model <- function(data, dv, design, id, stancode) {
  sampling(
    object = stancode,
    data = list(
      N = length(data[[dv]]),
      Y = data[[dv]],
      K = ncol(design),
      X = design,
      I = as.integer(data[[id]]),
      N_I = length(levels(data[[id]]))
    ),                      # named list of data
    chains = 4,             # number of Markov chains
    warmup = 1000,          # number of warmup iterations per chain
    iter = 2000,            # total number of iterations per chain
    cores = 4,              # number of cores (one per chain)
    refresh = 100,          # progress shown
    seed = 9857844,         # set seed
    control = list(         # configure sampler
       adapt_delta = .9
    ))}

# compile ---
stan_skellam_normal <- stan_model("skellam_normal.stan")
stan_skellam <- stan_model("skellam.stan")
stan_gaussian <- stan_model("gaussian.stan")

# fit ---
fit_skellam_normal <- fit_model(morestrous, "DS", model.matrix(DS ~ 1 + Dose*cPhase, morestrous), "Subject", stan_skellam_normal)
fit_skellam <- fit_model(morestrous, "DS", model.matrix(DS ~ 1 + Dose*cPhase, morestrous), "Subject", stan_skellam)
fit_gaussian <- fit_model(morestrous, "DS", model.matrix(DS ~ 1 + Dose*cPhase, morestrous), "Subject", stan_gaussian)

# PPC ---
# RNG
yrep_skellam_normal <- rstan::extract(fit_skellam_normal, "y_rep")$y_rep[sample(1:4000, 15),]
yrep_skellam <- rstan::extract(fit_skellam, "y_rep")$y_rep[sample(1:4000, 15),]
yrep_gaussian <- rstan::extract(fit_gaussian, "y_rep")$y_rep[sample(1:4000, 15),]

# Plotting
pp_check(morestrous$DS, round(yrep_gaussian), fun = ppc_bars) + xlim(-10, 20) + labs(title = "Gaussian", x = "CS - Pre-CS Head Entries") +
  pp_check(morestrous$DS, yrep_skellam, fun = ppc_bars) + xlim(-10, 20) + labs(title = "Skellam", x = "CS - Pre-CS Head Entries") +
  pp_check(morestrous$DS, yrep_skellam_normal, fun = ppc_bars) + xlim(-10, 20) + labs(title = "Skellam-Normal", x = "CS - Pre-CS Head Entries") +
  plot_layout(axes = "collect", guides = "collect")

