# final analyses for sensitization experiment behavioral data

# Lucas Watson
# Dec 2026

# load libraries ----------------------------------------------------------

# check for pacman, quietly install if not there
if (!requireNamespace('pacman', quietly = T)) {
  install.packages('pacman')
}

# load or install and load packages needed for analysis
pacman::p_load(tidyverse, glmmTMB, here, DHARMa)

# load model data ---------------------------------------------------------

# experiment 1
d1 <- read_csv(here('data', 'model_1_data.csv'))
ld1 <- read_csv(here('data', 'lmodel_1_data.csv'))

# experiment 2
d2 <- read_csv(here('data', 'model_2_data.csv'))
ld2 <- read_csv(here('data', 'lmodel_2_data.csv')) 

# look at final dataset
glimpse(d1)
glimpse(d2)
glimpse(ld1)
glimpse(ld2)

# fit models --------------------------------------------------------------

# trial by trial response count models
# like main analyses in manuscript, these models will be split by sex

# outcome: count (# of responses)

# predictors: response_type (head entry vs. lever press), cohort (litter), 
#   c_drug (standardized drug dose), c_trial (standardized trial id across all sessions)

# re: rat_id (rat), c_trial | rat_id (random slope of trial), 
#   response_type | rat_id (random slope of response type), 
#   c_trial:response_type | rat_id (random interaction of rt/trial)

# experiment 1

# split data
d1_male <- d1 |> 
  filter(sex == 'Male')

d1_female <- d1 |> 
  filter(sex != 'Male')

# factor and effect code cat predictors
d1_male <- d1_male |> 
  mutate(
    across(c(rat_id, response_type:sex), factor)
  )
d1_female <- d1_female |> 
  mutate(
    across(c(rat_id, response_type:sex), factor)
  )

# effect code cats
contrasts(d1_male$response_type) <- contr.sum(n_distinct(d1_male$response_type))
contrasts(d1_female$response_type) <- contr.sum(n_distinct(d1_female$response_type))
contrasts(d1_male$cohort) <- contr.sum(n_distinct(d1_male$cohort))
contrasts(d1_female$cohort) <- contr.sum(n_distinct(d1_female$cohort))

# fit models
m1_male <- glmmTMB(
  formula = count ~ response_type * c_drug * c_trial * cohort + (c_trial * response_type | rat_id),
  ziformula = ~ response_type * c_drug * c_trial * cohort + (c_trial * response_type | rat_id), 
  data = d1_male, 
  family = truncated_nbinom2
)
m1_female <- glmmTMB(
  formula = count ~ response_type * c_drug * c_trial * cohort + (c_trial * response_type | rat_id),
  ziformula = ~ response_type * c_drug * c_trial * cohort + (c_trial * response_type | rat_id), 
  data = d1_female, 
  family = truncated_nbinom2
)

# experiment 2

# split data
d2_male <- d2 |> 
  filter(sex == 'Male')

d2_female <- d2 |> 
  filter(sex != 'Male')

# factor and effect code cat predictors
d2_male <- d2_male |> 
  mutate(
    across(c(rat_id, response_type:sex), factor)
  )
d2_female <- d2_female |> 
  mutate(
    across(c(rat_id, response_type:sex), factor)
  )

# effect code cats
contrasts(d2_male$response_type) <- contr.sum(n_distinct(d2_male$response_type))
contrasts(d2_female$response_type) <- contr.sum(n_distinct(d2_female$response_type))
contrasts(d2_male$cohort) <- contr.sum(n_distinct(d2_male$cohort))
contrasts(d2_female$cohort) <- contr.sum(n_distinct(d2_female$cohort))

# fit models
m2_male <- glmmTMB(
  formula = count ~ response_type * c_drug * c_trial * cohort + (c_trial * response_type | rat_id),
  ziformula = ~ response_type * c_drug * c_trial * cohort + (c_trial * response_type | rat_id), 
  data = d2_male, 
  family = truncated_nbinom2
)
m2_female <- glmmTMB(
  formula = count ~ response_type * c_drug * c_trial * cohort + (c_trial * response_type | rat_id),
  ziformula = ~ response_type * c_drug * c_trial * cohort + (c_trial * response_type | rat_id), 
  data = d2_female, 
  family = truncated_nbinom2
)

# write to disk
write_rds(m1_male, here('fits', 'm1_male.rds'))
write_rds(m1_female, here('fits', 'm1_female.rds'))
write_rds(m2_male, here('fits', 'm2_male.rds'))
write_rds(m2_female, here('fits', 'm2_female.rds'))

# latency models ----------------------------------------------------------

# trial by trial response latency models

# outcome: latency (s to response)

# predictors: response_type (entry or lever press), cohort (litter),
#   c_drug (standardized drug dose), c_trial (standardized trial no. across all days)

# re: rat_id (rat), c_trial | rat_id (random slope of trial), 
#   response_type | rat_id (random slope of response type), 
#   c_trial:response_type | rat_id (random interaction of rt/trial)

# split data
ld1_male <- ld1 |> 
  filter(sex == 'Male')

ld1_female <- ld1 |> 
  filter(sex != 'Male')

# factor and effect code cat predictors
ld1_male <- ld1_male |> 
  mutate(
    across(c(rat_id, response_type:sex), factor)
  )
ld1_female <- ld1_female |> 
  mutate(
    across(c(rat_id, response_type:sex), factor)
  )

# effect code cats
contrasts(ld1_male$response_type) <- contr.sum(n_distinct(ld1_male$response_type))
contrasts(ld1_female$response_type) <- contr.sum(n_distinct(ld1_female$response_type))
contrasts(ld1_male$cohort) <- contr.sum(n_distinct(ld1_male$cohort))
contrasts(ld1_female$cohort) <- contr.sum(n_distinct(ld1_female$cohort))

# fit models
lm1_male <- glmmTMB(
  formula = latency ~ response_type * c_drug * c_trial * cohort + (c_trial * response_type | rat_id),
  ziformula = ~ response_type * c_drug * c_trial * cohort + (c_trial * response_type | rat_id), 
  data = ld1_male, 
  family = ziGamma(link = 'log')
)
lm1_female <- glmmTMB(
  formula = latency ~ response_type * c_drug * c_trial * cohort + (c_trial * response_type | rat_id),
  ziformula = ~ response_type * c_drug * c_trial * cohort + (c_trial * response_type | rat_id), 
  data = ld1_female, 
  family = ziGamma(link = 'log')
)

# experiment 2

# split data
ld2_male <- ld2 |> 
  filter(sex == 'Male')

ld2_female <- ld2 |> 
  filter(sex != 'Male')

# factor and effect code cat predictors
ld2_male <- ld2_male |> 
  mutate(
    across(c(rat_id, response_type:sex), factor)
  )
ld2_female <- ld2_female |> 
  mutate(
    across(c(rat_id, response_type:sex), factor)
  )

# effect code cats
contrasts(ld2_male$response_type) <- contr.sum(n_distinct(ld2_male$response_type))
contrasts(ld2_female$response_type) <- contr.sum(n_distinct(ld2_female$response_type))
contrasts(ld2_male$cohort) <- contr.sum(n_distinct(ld2_male$cohort))
contrasts(ld2_female$cohort) <- contr.sum(n_distinct(ld2_female$cohort))

# fit models
lm2_male <- glmmTMB(
  formula = latency ~ response_type * c_drug * c_trial * cohort + (c_trial * response_type | rat_id),
  ziformula = ~ response_type * c_drug * c_trial * cohort + (c_trial * response_type | rat_id), 
  data = ld2_male, 
  family = ziGamma(link = 'log')
)
lm2_female <- glmmTMB(
  formula = latency ~ response_type * c_drug * c_trial * cohort + (c_trial * response_type | rat_id),
  ziformula = ~ response_type * c_drug * c_trial * cohort + (c_trial * response_type | rat_id), 
  data = ld2_female, 
  family = ziGamma(link = 'log')
)

# write to disk
write_rds(lm1_male, here('fits', 'lm1_male.rds'))
write_rds(lm1_female, here('fits', 'lm1_female.rds'))
write_rds(lm2_male, here('fits', 'lm2_male.rds'))
write_rds(lm2_female, here('fits', 'lm2_female.rds'))

# quick look 
summary(m1_male)
summary(m1_female)
summary(m2_male)
summary(m2_female)

summary(lm1_male)
summary(lm1_female)
summary(lm2_male)
summary(lm2_female)
