# creating tidy tables and visualizations for autoshaping models

# Lucas Watson

# load libraries ---------------------------------------------------------

# check for pacman, quietly install if not there
if (!requireNamespace('pacman', quietly = T)) {
  install.packages('pacman')
}

# load or install and load packages needed for analysis
pacman::p_load(tidyverse, broom, here, DHARMa)

# load models and data ---------------------------------------------------

# find and load models
