# supplementary analysis: examine the correlations between empirical nest predation rate and predator species richness

library(tidyverse)
library(terra)
library(betareg)
library(ggplot2)
library(patchwork)

# ------------merge nest traits with predation rate data------------
# BirdTree-first matching strategy

# load data
crosswalk <- read_csv("data/input/trait/BirdLife-BirdTree crosswalk.csv")
to_match <- read_csv("data/input/predation_rate/predation_aggregate.csv")
nest_trait <- read_csv("data/input/trait/NestTrait_v2_202311.csv") %>%
    mutate(
        open = ifelse(
            NestStr_scrape + NestStr_platform + NestStr_cup > 0,
            1,
            0
        ),
        enclosed = ifelse(
            NestStr_dome +
                NestStr_dome_tunnel +
                NestStr_primary_cavity +
                NestStr_second_cavity >
                0,
            1,
            0
        ),
    )

# unique names in hbw and bt
hbw <- crosswalk %>%
    select(Species1) %>%
    distinct() # n=11169

bt <- crosswalk %>%
    select(Species3) %>%
    distinct() # n=9993

# create BT to HBW (BL) one-to-one crosswalk
bt_to_hbw <- crosswalk %>%
    select(Species3, Species1, Match.type) %>%
    filter(Species3 != "NA")

# deal with ManyBL to 1BT cases, detect where the second word in the string is
bt_to_hbw_uni <- bt_to_hbw %>%
    mutate(
        same_epithets = ifelse(
            word(Species1, 2) == word(Species3, 2),
            1,
            0
        )
    ) %>% # same epithet
    # adopted=1 if unambiguous (1BL→1BT or 1BL→ManyBT); for ManyBL→1BT, only if same epithet
    mutate(
        adopted = ifelse(
            Match.type %in%
                c("1BL to 1BT", "1BL to many BT") |
                (Match.type == "Many BL to 1BT" & same_epithets == 1),
            1,
            0
        )
    ) %>% # the rest BT species have no matched BL
    filter(adopted == 1) %>% # n=9967
    # filter out species3=Copsychus malabaricus and HBW=Kittacincla albiventris, keep Kittacincla malabarica
    filter(
        !(Species3 == "Copsychus malabaricus" &
            Species1 == "Kittacincla albiventris")
    ) %>%
    filter(
        !(Species3 == "Zosterops japonicus" & Species1 == "Zosterops simplex")
    )

# create a dataframe for unique names in to_match
to_match_uni <- to_match %>%
    select(Latin) %>%
    distinct() %>%
    mutate(Latin_nospace = str_replace_all(Latin, "_", " "))

# merge to_match_uni with bt_to_hbw_uni first (via BirdTree name)
matched_bt <- to_match_uni %>%
    left_join(
        bt_to_hbw_uni,
        by = c("Latin_nospace" = "Species3"),
        keep = TRUE
    ) %>%
    mutate(name_source = ifelse(!is.na(Species3), "BirdTree", NA_character_))

# for rows still unmatched, join with hbw via HBW name
matched_hbw <- matched_bt %>%
    filter(is.na(name_source)) %>%
    select(-Species3, -Species1, -Match.type, -same_epithets, -adopted) %>%
    left_join(hbw, by = c("Latin_nospace" = "Species1"), keep = TRUE) %>%
    mutate(
        name_source = ifelse(!is.na(Species1), "HBW", NA_character_),
        Species3 = NA_character_,
        Match.type = NA_character_,
        same_epithets = NA_real_,
        adopted = NA_real_
    )

matched <- bind_rows(
    matched_bt %>% filter(!is.na(name_source)),
    matched_hbw
)

# add nest traits from nt_tidy
matched_nt <- matched %>%
    left_join(nest_trait, by = c("Species1" = "Scientific_name"))


# ------------merge predation rate data with predator species richness data------------

# import predation rate data
predation <- read_csv("data/input/predation_rate/predation_aggregate.csv") %>%
    left_join(matched_nt, by = "Latin")

# import predator diversity raster
map_predator_diversity <- rast("data/processed/predator/predatorSR.tif")

# convert predation rate data points to mollweide preojction
points <- vect(predation, geom = c("Longitude", "Latitude"), crs = "EPSG:4326")
points_moll <- project(points, crs(map_predator_diversity))

# extract predator diversity values of the points
pdiv_val <- terra::extract(map_predator_diversity, points_moll)

# combine data
dt_combined <- data.frame(
    species = predation$Latin,
    DPR = predation$DPR,
    pdiv = pdiv_val$sum,
    open = predation$open,
    enclosed = predation$enclosed
) %>%
    filter(!is.na(DPR) & !is.na(pdiv))

dt_combined_open <- dt_combined %>% filter(open == 1)
dt_combined_enclosed <- dt_combined %>% filter(enclosed == 1)

# ------------beta regression------------

## for ALL nest types----
m_beta <- betareg::betareg(DPR ~ pdiv, data = dt_combined)
summary(m_beta)

# prediction grid on z-scale; back-transform for axis breaks
pdiv_seq <- seq(
    min(dt_combined$pdiv, na.rm = TRUE),
    max(dt_combined$pdiv, na.rm = TRUE),
    length.out = 200
)
dt_pline <- data.frame(
    pdiv = pdiv_seq
)
dt_pline$pred_beta <- predict(m_beta, newdata = dt_pline, type = "response")

## for OPEN nests----
m_open_beta <- betareg::betareg(DPR ~ pdiv, data = dt_combined_open)
summary(m_open_beta)
dt_pline$pred_open_beta <- predict(
    m_open_beta,
    newdata = dt_pline,
    type = "response"
)

# for ENCLOSED nests----
m_enclosed_beta <- betareg::betareg(DPR ~ pdiv, data = dt_combined_enclosed)
summary(m_enclosed_beta)
dt_pline$pred_enclosed_beta <- predict(
    m_enclosed_beta,
    newdata = dt_pline,
    type = "response"
)

# ------------Plotting------------
# shared theme
pub_theme <- theme_classic(base_size = 11) +
    theme(
        plot.title = element_text(hjust = 0.5, face = "bold", size = 11),
        axis.title = element_text(size = 10),
        axis.text = element_text(size = 9, color = "black"),
        legend.title = element_text(size = 11, face = "bold"),
        legend.text = element_text(size = 10),
        legend.position = "bottom",
        legend.key.size = unit(0.2, "cm"),
        legend.margin = margin(t = 2, unit = "pt"),
        panel.border = element_rect(
            color = "black",
            fill = NA,
            linewidth = 0.5
        ),
        strip.background = element_blank(),
        aspect.ratio = 1
    )

# shared axes
x_lab <- xlab("Predator species richness")
y_lab <- ylab("Daily predation rate")

# helper: extract estimate and p-value for a specific term from betareg model
beta_stats_generic <- function(mod, term) {
    row <- summary(mod)$coefficients$mu[term, c("Estimate", "Pr(>|z|)")]
    list(est = row[["Estimate"]], p = row[["Pr(>|z|)"]])
}

# format annotation label: β, r, p
stat_label <- function(est_val, p_val) {
    p_str <- if (is.na(p_val)) {
        "p = NA"
    } else if (p_val < 0.001) {
        "p < 0.001"
    } else {
        paste0("p = ", formatC(p_val, digits = 3, format = "f"))
    }
    paste0(
        "\u03B2 = ",
        formatC(est_val, digits = 3, format = "f"),
        ", ",
        p_str
    )
}

# compute stats
s_all <- beta_stats_generic(m_beta, "pdiv")
s_open <- beta_stats_generic(m_open_beta, "pdiv")
s_enclosed <- beta_stats_generic(m_enclosed_beta, "pdiv")

stats_all <- stat_label(
    s_all$est,
    s_all$p
)
stats_open <- stat_label(
    s_open$est,
    s_open$p
)
stats_enclosed <- stat_label(
    s_enclosed$est,
    s_enclosed$p
)

# panel A – all nests
p_DRR_all <-
    ggplot(dt_combined, aes(x = pdiv, y = DPR)) +
    geom_point(alpha = 0.45, size = 1.2, shape = 16) +
    geom_line(
        dt_pline,
        mapping = aes(x = pdiv, y = pred_beta),
        color = "#ed4242",
        linewidth = 0.8
    ) +
    x_lab +
    y_lab +
    ggtitle("All species") +
    annotate("text", x = 100, y = 0.35, label = stats_all, size = 3) +
    pub_theme

# panel B – open nests
p_DRR_open <-
    ggplot(dt_combined_open, aes(x = pdiv, y = DPR)) +
    geom_point(alpha = 0.45, size = 1.2, shape = 16) +
    geom_line(
        dt_pline,
        mapping = aes(x = pdiv, y = pred_open_beta),
        color = "#ed4242",
        linewidth = 0.8
    ) +
    x_lab +
    y_lab +
    ggtitle("Open nest species") +
    annotate("text", x = 100, y = 0.35, label = stats_open, size = 3) +
    pub_theme

# panel C – enclosed nests
p_DRR_enclosed <-
    ggplot(dt_combined_enclosed, aes(x = pdiv, y = DPR)) +
    geom_point(alpha = 0.45, size = 1.2, shape = 16) +
    geom_line(
        dt_pline,
        mapping = aes(x = pdiv, y = pred_enclosed_beta),
        color = "#ed4242",
        linewidth = 0.8
    ) +
    x_lab +
    y_lab +
    ggtitle("Enclosed nest species") +
    annotate("text", x = 100, y = 0.35, label = stats_enclosed, size = 3) +
    pub_theme

# combine with shared legend
p_combined <- (p_DRR_all | p_DRR_open | p_DRR_enclosed)
p_combined

# save
ggsave(
    "output/img/DPR_PSR.pdf",
    p_combined,
    width = 8,
    height = 3,
    device = cairo_pdf
)
