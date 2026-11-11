# model follow up, visualizing chains and probing significant effects

# Lucas Watson

# load libraries ----------------------------------------------------------

library(tidyverse)
library(brms)
library(bayesplot)
library(tidybayes)
library(marginaleffects)

source('util/classic_bn_theme.r')

# load fits ---------------------------------------------------------------

# load in models
b1_model <- read_rds('fits/b1_full_final.rds')
b2_model <- read_rds('fits/b2_full_final.rds')

# load in datasets
b1_data <- read_csv('data/model_1_data.csv')
b2_data <- read_csv('data/model_2_data.csv')

# attach datasets
set_modeldata(b1_model, b1_data)
set_modeldata(b2_model, b2_data)

# chain diagnostics -------------------------------------------------------

# visualize chain sampling behavior
draws1 <- tidy_draws(b1_model)
draws2 <- tidy_draws(b2_model)

plot(b1_model)
plot(b2_model)

# chains look good across both models, only questionable one is the variance of 
# the cohort intercept which doesn't look appreciably different from the prior

# parameter summary -------------------------------------------------------

# get a numerical summary of the model parameters
summary_table1 <- draws1 |> 
  summarise_draws() |> 
  filter(str_detect(variable, 'b_')) |> 
  mutate(
    across(mean:rhat, \(x) round(x, 2)), 
    across(ends_with('ESS'), round)
  ) |> 
  mutate(
    model = if_else(str_detect(variable, '_hu_'), 'hurdle', 'count'), 
    clean_term = variable |> 
      str_replace_all('^b_|\\d+|c_|hu_', '') |> 
      str_replace_all('_', ' ') |> 
      str_replace_all(':', ' x ')
  ) |> 
  mutate(
    term_level = str_count(clean_term, ' x ')
  ) |> 
  arrange(model, term_level)

# separate hurdle and count and arrange into markdown table
summary_table_hurdle1 <- summary_table1 |> 
  filter(model == 'hurdle') |> 
  select(mean:rhat, clean_term) |> 
  relocate(clean_term) |> 
  mutate(
    outside_zero = (q5 > 0 & q95 > 0) | (q5 < 0 & q95 < 0)
  ) |> 
  mutate(across(
    .cols = clean_term:q95,
    .fns = ~ ifelse(outside_zero, paste0("**", .x, "**"), as.character(.x))
  )) |> 
  select(-outside_zero) |> 
  knitr::kable(
    format = 'markdown',
    col.names = c('Parameter', 'Mean', 'Median', 'SD', 'MAD', 'Lower C.I.', 'Upper C.I.', 'Rhat')
  )

summary_table_count1 <- summary_table1 |> 
  filter(model == 'count') |> 
  select(mean:rhat, clean_term) |> 
  relocate(clean_term) |> 
  mutate(
    outside_zero = (q5 > 0 & q95 > 0) | (q5 < 0 & q95 < 0)
  ) |> 
  mutate(across(
    .cols = clean_term:q95,
    .fns = ~ ifelse(outside_zero, paste0("**", .x, "**"), as.character(.x))
  )) |> 
  select(-outside_zero) |> 
  knitr::kable(
    format = 'markdown',
    col.names = c('Parameter', 'Mean', 'Median', 'SD', 'MAD', 'Lower C.I.', 'Upper C.I.', 'Rhat')
  )

# get a numerical summary of the model parameters for second experiment
summary_table2 <- draws2 |> 
  summarise_draws() |> 
  filter(str_detect(variable, 'b_')) |> 
  mutate(
    across(mean:rhat, \(x) round(x, 2))
  ) |> 
  mutate(
    model = if_else(str_detect(variable, '_hu_'), 'hurdle', 'count'), 
    clean_term = variable |> 
      str_replace_all('^b_|\\d+|c_|hu_', '') |> 
      str_replace_all('_', ' ') |> 
      str_replace_all(':', ' x ')
  ) |> 
  mutate(
    term_level = str_count(clean_term, ' x ')
  ) |> 
  arrange(model, term_level)

# separate hurdle and count and arrange into markdown table
summary_table_hurdle2 <- summary_table2 |> 
  filter(model == 'hurdle') |> 
  select(mean:rhat, clean_term) |> 
  relocate(clean_term) |> 
  mutate(
    outside_zero = (q5 > 0 & q95 > 0) | (q5 < 0 & q95 < 0)
  ) |> 
  mutate(across(
    .cols = clean_term:q95,
    .fns = ~ ifelse(outside_zero, paste0("**", .x, "**"), as.character(.x))
  )) |> 
  select(-outside_zero) |> 
  knitr::kable(
    format = 'markdown',
    col.names = c('Parameter', 'Mean', 'Median', 'SD', 'MAD', 'Lower C.I.', 'Upper C.I.', 'Rhat')
  )

summary_table_count2 <- summary_table2 |> 
  filter(model == 'count') |> 
  select(mean:rhat, clean_term) |> 
  relocate(clean_term) |> 
  mutate(
    outside_zero = (q5 > 0 & q95 > 0) | (q5 < 0 & q95 < 0)
  ) |> 
  mutate(across(
    .cols = clean_term:q95,
    .fns = ~ ifelse(outside_zero, paste0("**", .x, "**"), as.character(.x))
  )) |> 
  select(-outside_zero) |> 
  knitr::kable(
    format = 'markdown',
    col.names = c('Parameter', 'Mean', 'Median', 'SD', 'MAD', 'Lower C.I.', 'Upper C.I.', 'Rhat')
  )

# kable tables for markdown report
write_lines(summary_table_hurdle1, 'tables/b1_hurdle_table.md')
write_lines(summary_table_hurdle2, 'tables/b2_hurdle_table.md')
write_lines(summary_table_count1, 'tables/b1_count_table.md')
write_lines(summary_table_count2, 'tables/b2_count_table.md')


# visualizing parameter comparisons ---------------------------------------

# clean up draws for plotting
draws1_long <- draws1 |>
  select(starts_with('b_')) |> 
  pivot_longer(everything(), names_to = 'par', values_to = 'draw') |> 
  mutate(
    par = factor(par),
    model = if_else(str_detect(par, '_hu_'), 'hurdle', 'count'), 
    clean_term = par |> 
      str_replace_all('^b_|\\d+|c_|hu_', '') |> 
      str_replace_all('_', ' ') |> 
      str_replace_all(':', ' x ')
  ) |> 
  mutate(
    term_level = if_else(str_detect(clean_term, 'Intercept'), -1, str_count(clean_term, ' x ')), 
    clean_term = fct_reorder(factor(clean_term), term_level), 
    experiment = 1
  )

draws2_long <- draws2 |>
  select(starts_with('b_')) |> 
  pivot_longer(everything(), names_to = 'par', values_to = 'draw') |> 
  mutate(
    par = factor(par),
    model = if_else(str_detect(par, '_hu_'), 'hurdle', 'count'), 
    clean_term = par |> 
      str_replace_all('^b_|\\d+|c_|hu_', '') |> 
      str_replace_all('_', ' ') |> 
      str_replace_all(':', ' x ')
  ) |> 
  mutate(
    term_level = if_else(str_detect(clean_term, 'Intercept'), -1, str_count(clean_term, ' x ')), 
    clean_term = fct_reorder(factor(clean_term), term_level), 
    experiment = 2
  )

# merge models
all_draws_long <- draws1_long |> 
  bind_rows(draws2_long) |> 
  mutate(
    experiment = factor(experiment)
  ) |> 
  group_by(experiment, model, clean_term) |> 
  mean_hdi(draw, .width = c(.5, .8, .95)) |> 
  ungroup() |> 
  filter(
    !(str_detect(clean_term, 'Intercept') & model == 'count' & .width == .95 & .upper - .lower < .1)
  ) # for some reason, this is outputting multiple means and errant ci values for specifically intercepts of count models

# create easy visual of effects for both models at once
all_draws_long |> 
  filter(.width == .95) |> 
  ggplot() +
  geom_vline(xintercept = 0, linetype = 3) +
  geom_pointinterval(
    aes(
      x = draw, 
      xmin = .lower, xmax = .upper,
      y = clean_term,
      color = experiment
    ),
    position = position_dodge(width = .5)
  ) +
  labs(
    x = 'Estimate', 
    y = ''
  ) +
  scale_x_continuous(breaks = seq(-2, 2, 1)) +
  scale_color_manual('Experiment', values = c('grey', 'grey30')) +
  classic_bn_theme() + 
  facet_wrap(~model, scale = 'free_x')

# save
ggsave('fig_output/exp_par_comparison.png', device = 'png', units = 'in', height = 6, width = 12, dpi = 300)

# plot out halfeyes for easy visual
b_halfeyes <- draws2 |> 
  select(starts_with('b_')) |> 
  pivot_longer(everything(), names_to = 'par', values_to = 'draw') |> 
  mutate(
    par = factor(par),
    mu_hu = if_else(str_detect(par, '_hu_'), 'hurdle', 'count')
  ) |> 
  # plot
  ggplot(aes(x = draw, y = par)) + 
  stat_halfeye(fill = 'grey', size = .05) + 
  geom_vline(xintercept = 0, linetype = 3) + 
  classic_bn_theme() + 
  facet_wrap(~mu_hu, scales = 'free_y')

# save
ggsave(plot = b_halfeyes, filename = 'fig_output/b2_halfeyes.png', device = 'png', width = 10, height = 5, units = 'in')

# variances
sd_halfeyes <- draws2 |> 
  select(starts_with('sd_')) |> 
  pivot_longer(everything(), names_to = 'par', values_to = 'draw') |> 
  mutate(
    par = factor(par)
  ) |> 
  # plot
  ggplot(aes(x = draw, y = par)) + 
  stat_halfeye(fill = 'grey', size = .1) + 
  geom_vline(xintercept = 0, linetype = 3) + 
  classic_bn_theme()

ggsave(plot = sd_halfeyes, filename = 'fig_output/sd2_halfeyes.png', device = 'png', width = 10, height = 6, units = 'in')

# parameter visualization -------------------------------------------------

# visualize interactions of interest

# clean up model data
plot_b1_data <- b1_data |> 
  mutate(
    response_type = factor(if_else(response_type == 'entries', 'Head entry', 'Lever press')), 
    drug_label = factor(
      c_drug, 
      levels = sort(unique(c_drug)), 
      labels = c('Saline', str_c(sort(unique(drug))[-1], ' mg/L'))
    )
  )

plot_b2_data <- b2_data |> 
  mutate(
    sex = factor(if_else(sex == 'M', 'Male', 'Female')),
    response_type = factor(if_else(response_type == 'entries', 'Head entry', 'Lever press')), 
    drug_label = factor(
      c_drug, 
      levels = sort(unique(c_drug)), 
      labels = c('Saline', str_c(sort(unique(drug))[-1], ' mg/L'))
    )
  )

# response type, sex, trial
preds <- b1_model |> 
  predictions(
    newdata = datagrid(
      sex = unique,
      response_type = unique, 
      c_trial = seq(min(b1_data$c_trial), max(b1_data$c_trial), length.out = 10)
    ),
    re_formula = NA # exclude uncertainty from REs?
  ) |> 
  posterior_draws()

preds |> 
  mutate(
    response_type = factor(if_else(response_type == 'entries', 'Head entry', 'Lever press'))
  ) |> 
  group_by(sex, response_type, c_trial) |> 
  median_qi(draw, .width = c(.5, .8, .95)) |> 
  mutate(
    obs_width = .upper - .lower
  ) |> 
  filter(!(.width == .95 & obs_width < .2)) |> 
  ggplot(aes(x = c_trial, y = draw)) + 
  geom_point(
    data = plot_b1_data, 
    aes(x = c_trial, y = count), 
    alpha = .1, 
    shape = 1
  ) +
  geom_lineribbon(
    aes(ymin = .lower, ymax = .upper, fill = factor(.width)), 
    alpha = .7, linewidth = .75
  ) + 
  scale_fill_manual('Quantile', values = c('grey40','grey80', 'grey95')) + 
  scale_x_continuous(
    'Trial', 
    breaks = seq(min(plot_b2_data$c_trial), max(plot_b2_data$c_trial), length.out = 10), 
    labels = round(seq(0, 96, length.out = 10), -1)
  ) + 
  labs(
    x = 'Trial', 
    y = '# Responses'
  ) + 
  classic_bn_theme() +
  facet_grid(cols = vars(response_type), rows = vars(sex))

ggsave('fig_output/b1_resp_trial_sex_ixn_w_data.png', device = 'png', width = 8, height = 6, units = 'in', dpi = 300)

# b2 model, how does opposite sign of effect change interpretation?
preds <- b2_model |> 
  predictions(
    newdata = datagrid(
      sex = unique,
      response_type = unique, 
      c_trial = seq(min(plot_b2_data$c_trial), max(plot_b2_data$c_trial), length.out = 10)
    ), 
    re_formula = NA # exclude uncertainty from REs?
  ) |> 
  posterior_draws()

preds |> 
  mutate(
    sex = factor(if_else(sex == 'M', 'Male', 'Female')), 
    response_type = factor(if_else(response_type == 'entries', 'Head entry', 'Lever press'))
  ) |> 
  group_by(sex, response_type, c_trial) |> 
  median_qi(draw, .width = c(.5, .8, .95)) |> 
  mutate(
    obs_width = .upper - .lower
  ) |> 
  filter(!(.width == .95 & obs_width < .2)) |> 
  ggplot(aes(x = c_trial, y = draw)) + 
  geom_point(
    data = plot_b2_data, 
    aes(x = c_trial, y = count), 
    alpha = .1, 
    shape = 1
  ) +
  geom_lineribbon(
    aes(ymin = .lower, ymax = .upper, fill = factor(.width)), 
    alpha = .7, linewidth = .75
  ) + 
  scale_fill_manual('Quantile', values = c('grey40','grey80', 'grey95')) + 
  scale_x_continuous(
    'Trial', 
    breaks = seq(min(plot_b2_data$c_trial), max(plot_b2_data$c_trial), length.out = 10), 
    labels = round(seq(0, 96, length.out = 10), -1)
  ) + 
  labs(
    x = 'Trial', 
    y = '# Responses'
  ) + 
  classic_bn_theme() +
  facet_grid(cols = vars(response_type), rows = vars(sex))

ggsave('fig_output/b2_resp_trial_sex_ixn_w_data.png', device = 'png', width = 8, height = 6, units = 'in', dpi = 300)

# response type by trial by drug interaction
preds <- b1_model |> 
  predictions(
    newdata = datagrid(
      c_drug = unique,
      response_type = unique, 
      c_trial = seq(min(plot_b2_data$c_trial), max(plot_b2_data$c_trial), length.out = 10)
    ), 
    re_formula = NA # exclude uncertainty from REs?
  ) |> 
  posterior_draws()

preds |> 
  mutate(
    response_type = factor(if_else(response_type == 'entries', 'Head entry', 'Lever press')), 
    drug_label = factor(
      c_drug, 
      levels = sort(unique(c_drug)), 
      labels = unique(plot_b1_data$drug_label)
    )
  ) |> 
  group_by(drug_label, response_type, c_trial) |> 
  median_qi(draw, .width = c(.5, .8, .95)) |> 
  mutate(
    obs_width = .upper - .lower
  ) |> 
  filter(!(.width == .95 & obs_width < .2)) |> 
  ggplot(aes(x = c_trial, y = draw)) + 
  geom_point(
    data = plot_b1_data, 
    aes(x = c_trial, y = count), 
    alpha = .1, 
    shape = 1
  ) +
  geom_lineribbon(
    aes(ymin = .lower, ymax = .upper, fill = factor(.width)), 
    alpha = .7, linewidth = .75
  ) + 
  scale_fill_manual('Quantile', values = c('grey40','grey80', 'grey95')) + 
  scale_x_continuous(
    'Trial', 
    breaks = seq(min(plot_b1_data$c_trial), max(plot_b1_data$c_trial), length.out = 10), 
    labels = round(seq(0, 96, length.out = 10), -1)
  ) + 
  labs(
    x = 'Trial', 
    y = '# Responses'
  ) + 
  classic_bn_theme() +
  facet_grid(cols = vars(response_type), rows = vars(drug_label))

ggsave('fig_output/b1_resp_trial_drug_ixn_w_data.png', device = 'png', width = 7, height = 8, units = 'in', dpi = 300)

# response type by trial by drug interaction
preds <- b2_model |> 
  predictions(
    newdata = datagrid(
      c_drug = unique,
      response_type = unique, 
      c_trial = seq(min(plot_b2_data$c_trial), max(plot_b2_data$c_trial), length.out = 10)
    ), 
    re_formula = NA # exclude uncertainty from REs?
  ) |> 
  posterior_draws()

preds |> 
  mutate(
    response_type = factor(if_else(response_type == 'entries', 'Head entry', 'Lever press')), 
    drug_label = factor(
      c_drug, 
      levels = sort(unique(c_drug)), 
      labels = unique(plot_b2_data$drug_label)
    )
  ) |> 
  group_by(drug_label, response_type, c_trial) |> 
  median_qi(draw, .width = c(.5, .8, .95)) |> 
  mutate(
    obs_width = .upper - .lower
  ) |> 
  filter(!(.width == .95 & obs_width < .2)) |> 
  ggplot(aes(x = c_trial, y = draw)) + 
  geom_point(
    data = plot_b2_data, 
    aes(x = c_trial, y = count), 
    alpha = .1, 
    shape = 1
  ) +
  geom_lineribbon(
    aes(ymin = .lower, ymax = .upper, fill = factor(.width)), 
    alpha = .7, linewidth = .75
  ) + 
  scale_fill_manual('Quantile', values = c('grey40','grey80', 'grey95')) + 
  scale_x_continuous(
    'Trial', 
    breaks = seq(min(plot_b2_data$c_trial), max(plot_b2_data$c_trial), length.out = 10), 
    labels = round(seq(0, 96, length.out = 10), -1)
  ) + 
  labs(
    x = 'Trial', 
    y = '# Responses'
  ) + 
  classic_bn_theme() +
  facet_grid(cols = vars(response_type), rows = vars(drug_label))

ggsave('fig_output/b2_resp_trial_drug_ixn_w_data.png', device = 'png', width = 7, height = 8, units = 'in', dpi = 300)


# hurdle effects ----------------------------------------------------------

# overall hurdle effects appear stronger, can visualize these by supplying dpar
# into predictions

# response type by trial by sex interaction
preds <- b1_model |> 
  predictions(
    newdata = datagrid(
      sex = unique,
      response_type = unique, 
      c_trial = seq(min(plot_b1_data$c_trial), max(plot_b1_data$c_trial), length.out = 10)
    ), 
    dpar = 'hu',
    re_formula = NA # exclude uncertainty from REs?
  ) |> 
  posterior_draws()

preds |> 
  mutate(
    response_type = factor(if_else(response_type == 'entries', 'Head entry', 'Lever press')), 
  ) |> 
  group_by(sex, response_type, c_trial) |> 
  median_qi(draw, .width = c(.5, .8, .95)) |> 
  mutate(
    across(c(draw, .upper, .lower), \(x) 1 - x),
    obs_width = abs((.upper - .lower) / .upper)
  ) |> 
  filter(!(.width == .95 & obs_width < .01)) |> 
  ggplot(aes(x = c_trial, y = draw)) + 
  geom_lineribbon(
    aes(ymin = .lower, ymax = .upper, fill = factor(.width)), 
    alpha = .7, linewidth = .75
  ) + 
  ylim(0, 1) +
  scale_fill_manual('Quantile', values = c('grey40','grey80', 'grey95')) + 
  scale_x_continuous(
    'Trial', 
    breaks = seq(min(plot_b1_data$c_trial), max(plot_b1_data$c_trial), length.out = 10), 
    labels = round(seq(0, 96, length.out = 10), -1)
  ) + 
  labs(
    x = 'Trial', 
    y = 'P(Response)'
  ) + 
  classic_bn_theme() +
  facet_grid(cols = vars(response_type), rows = vars(sex))

ggsave('fig_output/hu_b1_resp_trial_sex_ixn.png', device = 'png', width = 7, height = 6, units = 'in', dpi = 300)

preds <- b2_model |> 
  predictions(
    newdata = datagrid(
      sex = unique,
      response_type = unique, 
      c_trial = seq(min(plot_b2_data$c_trial), max(plot_b2_data$c_trial), length.out = 10)
    ), 
    dpar = 'hu',
    re_formula = NA # exclude uncertainty from REs?
  ) |> 
  posterior_draws()

preds |> 
  mutate(
    sex = factor(if_else(sex == 'M', 'Male', 'Female')), 
    response_type = factor(if_else(response_type == 'entries', 'Head entry', 'Lever press')) 
  ) |> 
  group_by(sex, response_type, c_trial) |> 
  median_qi(draw, .width = c(.5, .8, .95)) |> 
  mutate(
    across(c(draw, .upper, .lower), \(x) 1 - x),
    obs_width = abs((.upper - .lower) / .upper)
  ) |> 
  filter(!(.width == .95 & obs_width < .1)) |> 
  ggplot(aes(x = c_trial, y = draw)) + 
  geom_lineribbon(
    aes(ymin = .lower, ymax = .upper, fill = factor(.width)), 
    alpha = .7, linewidth = .75
  ) + 
  ylim(0, 1) +
  scale_fill_manual('Quantile', values = c('grey40','grey80', 'grey95')) + 
  scale_x_continuous(
    'Trial', 
    breaks = seq(min(plot_b2_data$c_trial), max(plot_b2_data$c_trial), length.out = 10), 
    labels = round(seq(0, 96, length.out = 10), -1)
  ) + 
  labs(
    x = 'Trial', 
    y = 'P(Response)'
  ) + 
  classic_bn_theme() +
  facet_grid(cols = vars(response_type), rows = vars(sex))

ggsave('fig_output/hu_b2_resp_trial_sex_ixn.png', device = 'png', width = 7, height = 6, units = 'in', dpi = 300)

# drug
preds <- b1_model |> 
  predictions(
    newdata = datagrid(
      c_drug = unique,
      response_type = unique, 
      c_trial = round(seq(min(plot_b2_data$c_trial), max(plot_b2_data$c_trial), length.out = 10), 5)
    ), 
    dpar = 'hu',
    re_formula = NA # exclude uncertainty from REs?
  ) |> 
  posterior_draws()

preds |> 
  mutate(
    response_type = factor(if_else(response_type == 'entries', 'Head entry', 'Lever press')), 
    drug_label = factor(
      c_drug, 
      levels = sort(unique(c_drug)), 
      labels = unique(plot_b1_data$drug_label)
    )
  ) |> 
  group_by(drug_label, response_type, c_trial) |> 
  median_qi(draw, .width = c(.5, .8, .95)) |> 
  mutate(
    across(c(draw, .upper, .lower), \(x) 1 - x),
    obs_width = abs((.upper - .lower) / .upper)
  ) |> 
  filter(!(.width == .95 & obs_width < .2)) |> 
  ggplot(aes(x = c_trial, y = draw)) + 
  geom_lineribbon(
    aes(ymin = .lower, ymax = .upper, fill = factor(.width)), 
    alpha = .7, linewidth = .75
  ) + 
  scale_fill_manual('Quantile', values = c('grey40','grey80', 'grey95')) + 
  scale_x_continuous(
    'Trial', 
    breaks = seq(min(plot_b1_data$c_trial), max(plot_b1_data$c_trial), length.out = 10), 
    labels = round(seq(0, 96, length.out = 10), -1)
  ) + 
  labs(
    x = 'Trial', 
    y = 'P(Response)'
  ) + 
  classic_bn_theme() +
  facet_grid(cols = vars(response_type), rows = vars(drug_label))

ggsave('fig_output/hu_b1_resp_trial_drug_ixn.png', device = 'png', width = 7, height = 8, units = 'in', dpi = 300)

# response type by trial by drug interaction
preds <- b2_model |> 
  predictions(
    newdata = datagrid(
      c_drug = unique,
      response_type = unique, 
      c_trial = seq(min(plot_b2_data$c_trial), max(plot_b2_data$c_trial), length.out = 10)
    ), 
    dpar = 'hu',
    re_formula = NA # exclude uncertainty from REs?
  ) |>
  posterior_draws()

prd <- preds |>
  mutate(
    response_type = factor(if_else(response_type == 'entries', 'Head entry', 'Lever press')), 
    drug_label = factor(
      c_drug, 
      levels = sort(unique(c_drug)), 
      labels = unique(plot_b2_data$drug_label)
    )
  ) |> 
  group_by(drug_label, response_type, c_trial) |> 
  median_qi(draw, .width = c(.5, .8, .95)) |> 
  mutate(
    across(c(draw, .upper, .lower), \(x) 1 - x)
  ) |> 
  mutate(
    sum_dist = (.upper - draw) + (draw - .lower), 
    interval = .upper - .lower
  ) |> 
  group_by(drug_label, response_type, c_trial, draw, .width) |> 
  filter(sum_dist == min(sum_dist))
  
prd |> 
  ggplot(aes(x = c_trial, y = draw)) + 
  geom_lineribbon(
    aes(ymin = .lower, ymax = .upper, fill = factor(.width)), 
    alpha = .7, linewidth = .75
  ) + 
  scale_fill_manual('Quantile', values = c('grey40','grey80', 'grey95')) + 
  scale_x_continuous(
    'Trial', 
    breaks = seq(min(plot_b2_data$c_trial), max(plot_b2_data$c_trial), length.out = 10), 
    labels = round(seq(0, 96, length.out = 10), -1)
  ) + 
  labs(
    x = 'Trial', 
    y = 'P(Response)'
  ) + 
  classic_bn_theme() +
  facet_grid(cols = vars(response_type), rows = vars(drug_label))

ggsave('fig_output/hu_b2_resp_trial_drug_ixn.png', device = 'png', width = 7, height = 8, units = 'in', dpi = 300)

