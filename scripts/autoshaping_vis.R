# creating tidy tables and visualizations for autoshaping models

# Lucas Watson
# December 2026

# load libraries ---------------------------------------------------------

# check for pacman, quietly install if not there
if (!requireNamespace('pacman', quietly = T)) {
  install.packages('pacman')
}

# load or install and load packages needed for analysis
pacman::p_load(tidyverse, broom.mixed, here, DHARMa, emmeans, marginaleffects)

# theme for plots
source('util/classic_bn_theme.r')

# load models and data ---------------------------------------------------

# find and load models
model_names <- list.files(here('fits'), full.names = T)

model_names <- model_names[str_detect(model_names, 'm\\d_')]

# load models
lm1_f <- read_rds(model_names[1])
lm1_m <- read_rds(model_names[2])
lm2_f <- read_rds(model_names[3])
lm2_m <- read_rds(model_names[4])
rm1_f <- read_rds(model_names[5])
rm1_m <- read_rds(model_names[6])
rm2_f <- read_rds(model_names[7])
rm2_m <- read_rds(model_names[8])

# load model datasets
# experiment 1
d1 <- read_csv(here('data', 'model_1_data.csv'))
ld1 <- read_csv(here('data', 'lmodel_1_data.csv'))

# grab dfs and create model datasets
d2 <- read_csv(here('data', 'model_2_data.csv'))
ld2 <- read_csv(here('data', 'lmodel_2_data.csv')) 

d1 <- d1 |> 
  mutate(
    across(c(rat_id, response_type:sex), factor)
  )
ld1 <- ld1 |> 
  mutate(
    across(c(rat_id, response_type:sex), factor)
  )

d2 <- d2 |> 
  mutate(
    across(c(rat_id, response_type:sex), factor)
  )

ld2 <- ld2 |> 
  mutate(
    across(c(rat_id, response_type:sex), factor)
  )

d1_female <- d1 |> 
  filter(sex == 'Female')
d1_male <- d1 |> 
  filter(sex == 'Male')
d2_female <- d2 |> 
  filter(sex == 'Female')
d2_male <- d2 |> 
  filter(sex == 'Male')
ld1_female <- ld1 |> 
  filter(sex == 'Female')
ld1_male <- ld1 |> 
  filter(sex == 'Male')
ld2_female <- ld2 |> 
  filter(sex == 'Female')
ld2_male <- ld2 |> 
  filter(sex == 'Male')

# create summary tables ---------------------------------------------------

# helper util for turning model summary into markdown table
make_markdown_table <- function(model_obj, file_name, model_component) {
  
  # tidy with broom.mixed
  tab <- tidy(model_obj)
  
  # keep only FEs, clean up model term and component names
  clean_tab <- tab |> 
    filter(effect == 'fixed') |> 
    
    # remove clutter from term names, round numbers, create p value cutoff
    mutate(
      clean_term = term |> 
        str_replace_all('c_|1', '') |> 
        str_replace_all('_', ' ') |> 
        str_replace_all(':', ' x '), 
      clean_term = if_else(
        str_detect(clean_term, 'cohort[a-z]+'), str_replace_all(clean_term, 'cohort', ''), clean_term
      ),
      model_component = if_else(component == 'cond', model_component, 'hurdle'), 
      across(estimate:statistic, \(x) round(x, 2)), 
      p.value = if_else(p.value < .001, '<0.001', as.character(round(p.value, 3))), 
      sig = if_else(p.value < .05, T, F)
    ) |> 
    
    # add markdown bolding to significant effects
    mutate(
      across(everything(), \(x) ifelse(sig, paste0("**", x, "**"), as.character(x)))
    ) |> 
    
    # remove terms and rearrange
    select(-c(effect:group, term, sig)) |> 
    relocate(model_component, clean_term) |> 
    
    # write to markdown table
    knitr::kable(
      format = 'markdown',
      col.names = c('Model component', 'Term', 'Estimate', 'SE', 't', 'p')
    )
  
  # write to disk with supplied name
  write_lines(clean_tab, file = here('tables', file_name))
}

# create and write tables for report
make_markdown_table(lm1_f, 'lm1_female.md', 'latency')
make_markdown_table(lm1_m, 'lm1_male.md', 'latency')
make_markdown_table(lm2_f, 'lm2_female.md', 'latency')
make_markdown_table(lm2_m, 'lm2_male.md', 'latency')
make_markdown_table(rm1_f, 'm1_female.md', 'count')
make_markdown_table(rm1_m, 'm1_male.md', 'count')
make_markdown_table(rm2_f, 'm2_female.md', 'count')
make_markdown_table(rm2_m, 'm2_male.md', 'count')

# visual parameter summary ------------------------------------------------

# also make a visualization for comparison across sex/experiment

# cohort effects vary across experiments, so maybe plot each experiment and 
# break down with color by sex, could facet but would need free_y

# experiment 1

f <- tidy(lm1_f) |> 
  filter(effect == 'fixed') |> 
  add_column(experiment = 1, sex = 'Female')
m <- tidy(lm1_m) |> 
  filter(effect == 'fixed') |> 
  add_column(experiment = 1, sex = 'Male')

alltogether <- bind_rows(f, m) |> 
  mutate(
    clean_term = term |> 
      str_replace_all('c_|1', '') |> 
      str_replace_all('_', ' ') |> 
      str_replace_all(':', ' x '), 
    sig = if_else(p.value < .05, T, F),
    model_component = if_else(component == 'cond', 'latency', 'hurdle')
  ) |> 
  
  # arrange terms
  mutate(
    term_level = str_count(clean_term, ' x '), 
    clean_term = fct_reorder(clean_term, term_level)
  )

alltogether |> 
  filter(clean_term != '(Intercept)') |> 
  ggplot(aes(x = estimate, y = factor(clean_term), color = factor(sig), linetype = factor(sex))) + 
  
  geom_pointrange(
    aes(xmin = estimate - 2 * std.error, xmax = estimate + 2 * std.error), 
    position = position_dodge(orientation = 'y', width = 1)
  ) + 
  
  geom_vline(xintercept = 0, linetype = 1, color = 'grey') + 
  
  # labels
  labs(
    x = 'Estimate', 
    y = '', 
    title = 'Experiment 1', 
    caption = 'Black point intervals are significant at p < .05 level. Bars represent +/- 2 S.E.'
  ) +
  
  # scales
  scale_color_manual(guide = 'none', values = c('grey', 'black')) +
  scale_linetype_manual('Sex', values = c(3, 1)) + 
  
  # theme
  classic_bn_theme() +
  theme(
    legend.key.width = unit(.5, 'in')
  ) +
  
  # facets
  facet_wrap(~model_component, scales = 'free_x')

# save
ggsave(
  here('fig_output', 'ld1_intervals.png'), device = 'png', 
  width = 10, height = 5, units = 'in', dpi = 300
)

# experiment 2

f <- tidy(lm2_f) |> 
  filter(effect == 'fixed') |> 
  add_column(experiment = 2, sex = 'Female')
m <- tidy(lm2_m) |> 
  filter(effect == 'fixed') |> 
  add_column(experiment = 2, sex = 'Male')

alltogether <- bind_rows(f, m) |> 
  mutate(
    clean_term = term |> 
      str_replace_all('c_|1', '') |> 
      str_replace_all('_', ' ') |> 
      str_replace_all(':', ' x '), 
    sig = if_else(p.value < .05, T, F),
    model_component = if_else(component == 'cond', 'latency', 'hurdle')
  ) |> 
  
  # arrange terms
  mutate(
    term_level = str_count(clean_term, ' x '), 
    clean_term = fct_reorder(clean_term, term_level)
  )

alltogether |> 
  filter(clean_term != '(Intercept)') |> 
  ggplot(aes(x = estimate, y = factor(clean_term), color = factor(sig), linetype = factor(sex))) + 
  
  geom_pointrange(
    aes(xmin = estimate - 2 * std.error, xmax = estimate + 2 * std.error), 
    position = position_dodge(orientation = 'y', width = 1)
  ) + 
  
  geom_vline(xintercept = 0, linetype = 1, color = 'grey') + 
  
  # labels
  labs(
    x = 'Estimate', 
    y = '', 
    title = 'Experiment 2', 
    caption = 'Black point intervals are significant at p < .05 level. Bars represent +/- 2 S.E.'
  ) +
  
  # scales
  scale_color_manual(guide = 'none', values = c('grey', 'black')) +
  scale_linetype_manual('Sex', values = c(3, 1)) + 
  
  # theme
  classic_bn_theme() +
  theme(
    legend.key.width = unit(.5, 'in')
  ) +
  
  # facets
  facet_wrap(~model_component, scales = 'free_x')

# save
ggsave(
  here('fig_output', 'ld2_intervals.png'), device = 'png', 
  width = 10, height = 5, units = 'in', dpi = 300
)

# count

# experiment 1

f <- tidy(rm1_f) |> 
  filter(effect == 'fixed') |> 
  add_column(experiment = 1, sex = 'Female')
m <- tidy(rm1_m) |> 
  filter(effect == 'fixed') |> 
  add_column(experiment = 1, sex = 'Male')

alltogether <- bind_rows(f, m) |> 
  mutate(
    clean_term = term |> 
      str_replace_all('c_|1', '') |> 
      str_replace_all('_', ' ') |> 
      str_replace_all(':', ' x '), 
    sig = if_else(p.value < .05, T, F),
    model_component = if_else(component == 'cond', 'count', 'hurdle')
  ) |> 
  
  # arrange terms
  mutate(
    term_level = str_count(clean_term, ' x '), 
    clean_term = fct_reorder(clean_term, term_level)
  )

alltogether |> 
  filter(clean_term != '(Intercept)') |> 
  ggplot(aes(x = estimate, y = factor(clean_term), color = factor(sig), linetype = factor(sex))) + 
  
  geom_pointrange(
    aes(xmin = estimate - 2 * std.error, xmax = estimate + 2 * std.error), 
    position = position_dodge(orientation = 'y', width = 1)
  ) + 
  
  geom_vline(xintercept = 0, linetype = 1, color = 'grey') + 
  
  # labels
  labs(
    x = 'Estimate', 
    y = '', 
    title = 'Experiment 1', 
    caption = 'Black point intervals are significant at p < .05 level. Bars represent +/- 2 S.E.'
  ) +
  
  # scales
  scale_color_manual(guide = 'none', values = c('grey', 'black')) +
  scale_linetype_manual('Sex', values = c(3, 1)) + 
  
  # theme
  classic_bn_theme() +
  theme(
    legend.key.width = unit(.5, 'in')
  ) +
  
  # facets
  facet_wrap(~model_component, scales = 'free_x')

# save
ggsave(
  here('fig_output', 'cd1_intervals.png'), device = 'png', 
  width = 10, height = 5, units = 'in', dpi = 300
)

# experiment 2

f <- tidy(rm2_f) |> 
  filter(effect == 'fixed') |> 
  add_column(experiment = 2, sex = 'Female')
m <- tidy(rm2_m) |> 
  filter(effect == 'fixed') |> 
  add_column(experiment = 2, sex = 'Male')

alltogether <- bind_rows(f, m) |> 
  mutate(
    clean_term = term |> 
      str_replace_all('c_|1', '') |> 
      str_replace_all('_', ' ') |> 
      str_replace_all(':', ' x '), 
    sig = if_else(p.value < .05, T, F),
    model_component = if_else(component == 'cond', 'count', 'hurdle')
  ) |> 
  
  # arrange terms
  mutate(
    term_level = str_count(clean_term, ' x '), 
    clean_term = fct_reorder(clean_term, term_level)
  )

alltogether |> 
  filter(clean_term != '(Intercept)') |> 
  ggplot(aes(x = estimate, y = factor(clean_term), color = factor(sig), linetype = factor(sex))) + 
  
  geom_pointrange(
    aes(xmin = estimate - 2 * std.error, xmax = estimate + 2 * std.error), 
    position = position_dodge(orientation = 'y', width = 1)
  ) + 
  
  geom_vline(xintercept = 0, linetype = 1, color = 'grey') + 
  
  # labels
  labs(
    x = 'Estimate', 
    y = '', 
    title = 'Experiment 2', 
    caption = 'Black point intervals are significant at p < .05 level. Bars represent +/- 2 S.E.'
  ) +
  
  # scales
  scale_color_manual(guide = 'none', values = c('grey', 'black')) +
  scale_linetype_manual('Sex', values = c(3, 1)) + 
  
  # theme
  classic_bn_theme() +
  theme(
    legend.key.width = unit(.5, 'in')
  ) +
  
  # facets
  facet_wrap(~model_component, scales = 'free_x')

# save
ggsave(
  here('fig_output', 'cd2_intervals.png'), device = 'png', 
  width = 10, height = 5, units = 'in', dpi = 300
)

# high-level interactions -------------------------------------------------

# noticed that models of female rats found high-level cohort interactions that 
# were not present for the males, lets explore that further with some plots

# experiment 1 ------------------------------------------------------------

# response type, drug, cohort
rm1_f_preds <- rm1_f |> 
  predictions(
    newdata = datagrid(
      c_drug = unique,
      cohort = unique,
      response_type = unique
    ), 
    re.form = NA
  )

# maybe add raw data? 
rm1_f_preds |> 
  ggplot() + 
  geom_col(aes(x = factor(c_drug), y = estimate), fill = 'grey', width = .6) +
  geom_errorbar(
    aes(x = factor(c_drug), y = estimate, ymin = conf.low, ymax = conf.high), 
    width = .2
  ) + 
  geom_point(
    data = d1_female, 
    aes(x = factor(c_drug), y = count, group = factor(rat)), 
    stat = 'summary',
    fun = 'mean',
    alpha = .6,
    shape = 1,
    position = position_jitterdodge(jitter.height = 0, dodge.width = .1)
  ) +
  geom_hline(yintercept = 0, linetype = 3, color = 'grey30') +
  # labels
  labs(
    y = '# Responses', 
    title = 'Experiment 1',
    subtitle = 'Females', 
    caption = 'Error bars represent 95% C.I., circles represent individual mean responses.'
  ) + 
  
  # scales
  scale_x_discrete(
    'Drug dose', labels = c('Saline', str_c(unique(d1_female$drug)[-1], ' mg/kg'))
  ) + 
  
  classic_bn_theme() + 
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  facet_grid(
    cols = vars(response_type), 
    rows = vars(cohort), 
    labeller = labeller(
      response_type = c('entries' = 'Head entries', 'lever' = 'Lever presses'), 
      cohort = c('jackson_a' = 'Jackson A', 'jackson_c' = 'Jackson C', 'page_6' = 'Page 6')
    )
  )

# save
ggsave(
  here('fig_output', 'exp1_f_rt_drug_cohort.png'), device = 'png', 
  width = 6, height = 8, units = 'in', dpi = 300
)


