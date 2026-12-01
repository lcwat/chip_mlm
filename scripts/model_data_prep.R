# goal/sign tracking Poisson GLMM

# Lucas Watson

# load libraries ----------------------------------------------------------

library(here)
library(tidyverse)

# load data ---------------------------------------------------------------

# model remains the same across exp, slightly different data structure requires
# loading in clean data slightly differently
rd1 <- read_csv('data/exp_1_data_long.csv', col_types = 'fffiiiffdifi')
rd2 <- read_csv('data/exp_2_data_long.csv', col_types = 'fffiiiffdiifi')


# data preparation --------------------------------------------------------

# count data --------------------------------------------------------------

# clean up into format we need, need to aggregate responses across LR for both
# levers and head entries

# remove everything that is not our desired count outcome
d1 <- rd1 |> 
  filter(str_detect(response_data_type, 'responses'))

# parse response objects into broad types: lever/entries, then aggregate counts
agg_d1 <- d1 |> 
  mutate(
    response_type = factor(str_extract(response_object, '[a-z]+(?=-)'))
  ) |> 
  group_by(rat_id, trial_id, response_type) |> 
  summarize(
    across(c(rat:day), unique),
    count = sum(response)
  ) |> 
  ungroup()

# apply codings where applicable and create centered variables within rats
agg_d1 <- agg_d1 |> 
  mutate(
    c_drug = as.numeric(scale(drug))
  ) |> 
  group_by(rat_id) |> 
  mutate(
    c_trial = as.numeric(scale(trial_id))
  ) |> 
  ungroup()

# contrast coding for cats
contrasts(agg_d1$response_type) <- contr.sum(n_distinct(agg_d1$response_type))
contrasts(agg_d1$sex) <- contr.sum(n_distinct(agg_d1$sex))

# exp 1 only! 
# clean up cohort names to remove unnecessary spaces and concatenate with _
agg_d1 <- agg_d1 |> 
  mutate(
    cohort = factor(str_remove(str_replace(str_to_lower(agg_d1$cohort), ' ', '_'), ' '))
  )

# remove everything that is not our desired count outcome
d2 <- rd2 |> 
  filter(str_detect(response_data_type, 'responses'))

# parse response objects into broad types: lever/entries, then aggregate counts
agg_d2 <- d2 |> 
  mutate(
    response_type = factor(str_extract(response_object, '[a-z]+(?=-)')), 
    sex = factor(if_else(sex == 'M', 'Male', 'Female'))
  ) |> 
  group_by(rat_id, trial_id, response_type) |> 
  summarize(
    across(c(rat:day), unique),
    count = sum(response)
  ) |> 
  ungroup()

# apply codings where applicable and create centered variables within rats
agg_d2 <- agg_d2 |> 
  mutate(
    c_drug = as.numeric(scale(drug))
  ) |> 
  group_by(rat_id) |> 
  mutate(
    c_trial = as.numeric(scale(trial_id))
  ) |> 
  ungroup()

# contrast coding for cats
contrasts(agg_d2$response_type) <- contr.sum(n_distinct(agg_d2$response_type))
contrasts(agg_d2$sex) <- contr.sum(n_distinct(agg_d2$sex))

# write to csv
write_csv(agg_d1, 'data/model_1_data.csv')
write_csv(agg_d2, 'data/model_2_data.csv')

# take a look
glimpse(agg_d1)
summary(agg_d1)
summary(agg_d2)

# latency data ------------------------------------------------------------

# grab latencies
ld1 <- rd1 |> 
  filter(str_detect(response_data_type, 'latency'))

# combine L/R, break down simply by response type, taking earliest response
# for either l/r
agg_ld1 <- ld1 |> 
  mutate(
    response_type = factor(str_extract(response_object, '[a-z]+(?=-)')), 
    response_type = factor(if_else(response_type == 'entlat', 'entry', 'lever'))
  ) |> 
  group_by(rat_id, trial_id, response_type) |> 
  summarize(
    across(c(rat:day), unique),
    latency = min(response)
  ) |> 
  ungroup()

agg_ld1 <- agg_ld1 |> 
  mutate(
    cohort = factor(str_remove(str_replace(str_to_lower(agg_ld1$cohort), ' ', '_'), ' '))
  )

# because censored latencies likely represent exclusive sign/goal tracking, I'm 
# opting to use a hurdle gamma model (similar rationale to the response counts)

# this means we need to recode the 1199/1200 ms latencies into 0ms (no response)
agg_ld1 <- agg_ld1 |> 
  mutate(
    latency = if_else(latency >= 1199, 0, latency)
  )

# # view data
# agg_ld1 |> 
#   mutate(cens = if_else(latency == 0, 'cens', 'not_cens')) |> 
#   count(cens) |> 
#   mutate(p = n / sum(n))
# 
# hist(agg_ld1$latency, breaks = 60)

# roughly 33% are non-responses, fine for hurdle model

# create standardized variables for drug and trial
agg_ld1 <- agg_ld1 |> 
  mutate(
    c_drug = as.numeric(scale(drug))      # GM scaling
  ) |> 
  group_by(rat_id) |> 
  mutate(
    c_trial = as.numeric(scale(trial_id)) # within rat/cluster scaling
  ) |> 
  ungroup()

glimpse(agg_ld1)

# experiment 2

unique(d2$response_data_type)

# grab latencies
ld2 <- rd2 |> 
  filter(str_detect(response_data_type, 'latency'))

# d2 is slightly different w the response type labels containing info

# combine L/R, break down simply by response type, taking earliest response
# for either l/r
agg_ld2 <- ld2 |> 
  mutate(
    response_type = factor(str_extract(response_data_type, 'entry|lever')),
    sex = factor(if_else(sex == 'M', 'Male', 'Female')) 
  ) |> 
  group_by(rat_id, trial_id, response_type) |> 
  summarize(
    across(c(rat:day), unique),
    latency = min(response)
  ) |> 
  ungroup()

# because censored latencies likely represent exclusive sign/goal tracking, I'm 
# opting to use a hurdle gamma model (similar rationale to the response counts)

# this means we need to recode the 1199/1200 ms latencies into 0ms (no response)
agg_ld2 <- agg_ld2 |> 
  mutate(
    latency = if_else(latency >= 1199, 0, latency)
  )

# # view data
# agg_ld2 |>
#   mutate(cens = if_else(latency == 0, 'cens', 'not_cens')) |>
#   count(cens) |>
#   mutate(p = n / sum(n))
# 
# hist(agg_ld2$latency, breaks = 60)

# roughly 36% are non-responses, fine for hurdle model

# create standardized variables for drug and trial
agg_ld2 <- agg_ld2 |> 
  mutate(
    c_drug = as.numeric(scale(drug))      # GM scaling
  ) |> 
  group_by(rat_id) |> 
  mutate(
    c_trial = as.numeric(scale(trial_id)) # within rat/cluster scaling
  ) |> 
  ungroup()

glimpse(agg_ld2)

# write to disk
write_csv(agg_ld1, here('data', 'lmodel_1_data.csv'))
write_csv(agg_ld2, here('data', 'lmodel_2_data.csv'))
