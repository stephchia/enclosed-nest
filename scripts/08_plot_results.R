# generate coefficient plots and partial effect plots

# required library
library(dplyr)
library(ggplot2)
library(ggpubr) # ggarrange

# load functions
source("scripts/fun_plot.R")

# ----------------------------------------------------------
# model version (SELECT AND RUN ONE BLOCK ONLY)
# ----------------------------------------------------------
# global, consensus tree, predation (main)
if (TRUE) {
  data_version <- ""
  model_version <- "pred"
  multitree <- FALSE
}
# # global, consensus tree, climate (main)
# if (TRUE) {
#   data_version <- ""
#   model_version <- "clim"
#   multitree <- FALSE
# }
# # global, multiple trees, predation (supplementary)
# if (TRUE) {
#   data_version <- ""
#   model_version <- "pred"
#   multitree <- TRUE
# }
# # global, multiple trees, climate (supplementary)
# if (TRUE) {
#   data_version <- ""
#   model_version <- "clim"
#   multitree <- TRUE
# }
# # Northern hemisphere, consensus tree, predation (supplementary)
# if (TRUE) {
#   data_version <- "_north"
#   model_version <- "pred"
#   multitree <- FALSE
# }
# # Northern hemisphere, consensus tree, climate (supplementary)
# if (TRUE) {
#   data_version <- "_north"
#   model_version <- "clim"
#   multitree <- FALSE
# }
# # Northern hemisphere, multiple trees, predation (supplementary)
# if (TRUE) {
#   data_version <- "_north"
#   model_version <- "pred"
#   multitree <- TRUE
# }
# # Northern hemisphere, multiple trees, climate (supplementary)
# if (TRUE) {
#   data_version <- "_north"
#   model_version <- "clim"
#   multitree <- TRUE
# }

# ----------------------------------------------------------
#  plot and save
# ----------------------------------------------------------
if (TRUE) {
  path_out <- "output/img/"
  process_all_data(data_version, model_version, multitree)
  suffix <- ifelse(isTRUE(multitree), "_multi.pdf", ".pdf")

  # generate coefficient plots and save (Figures 3, S8-10, S12)
  xlim <- if (data_version == "_north") c(-.5, .5) else c(-.3, .3)
  p1 <- plot_coef(dt_enclosed_all, xlim, F)
  p2 <- plot_coef(dt_dome_all, xlim, F)
  p3 <- plot_coef(dt_cavity_all, xlim, F)
  ggarrange(p1, p2, p3, ncol = 3, nrow = 1)
  ggsave(
    filename = paste0(
      path_out,
      "forest_",
      model_version,
      data_version,
      suffix
    ),
    width = 8,
    height = 4
  )

  # generate partial effect plots and save (Figures S4-6 and componenets of Figures 4, S7, S11)
  pep_width <- ifelse(
    model_version == "pred",
    6,
    ifelse(model_version == "clim", 4, 10)
  )
  plot_pep_all("enclosed", ds, coefs_enc)
  ggsave(
    filename = paste0(
      path_out,
      "pep_enclosed_",
      model_version,
      data_version,
      suffix
    ),
    width = pep_width,
    height = 6
  )
  plot_pep_all("dome", ds, coefs_dom)
  ggsave(
    filename = paste0(
      path_out,
      "pep_dome_",
      model_version,
      data_version,
      suffix
    ),
    width = pep_width,
    height = 6
  )
  plot_pep_all("cavity", ds, coefs_cav)
  ggsave(
    filename = paste0(
      path_out,
      "pep_cavity_",
      model_version,
      data_version,
      suffix
    ),
    width = pep_width,
    height = 6
  )
}
