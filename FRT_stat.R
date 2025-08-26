# ============================
# analysis_glm.R
# ============================
# R 4.3.1 — Negative binomial GLMs for depressive symptoms and GLM for homestay
# Dependencies: MASS, broom, dplyr, tidyr, readr, purrr, car, effectsize


suppressPackageStartupMessages({
library(MASS)
library(broom)
library(dplyr)
library(tidyr)
library(readr)
library(purrr)
library(car)
library(effectsize)
})


# Helper to z-scale continuous predictors (not factors) --------------------
z <- function(x) as.numeric(scale(x))
std <- cleaned %>% mutate(
z_age = z(age),
z_dep0 = z(dep0),
z_home = z(homestay),
z_conn_r_sad = z(conn_r_prec_sfg_sad),
z_conn_l_ang = z(conn_l_prec_sfg_angry),
z_lpp_sad = z(lpp_sad),
z_lpp_ang = z(lpp_angry)
)


# Options for Type-III tests in linear models
options(contrasts = c("contr.treatment","contr.poly"))


# -------------------------------------------------------------------------
# 2) Negative binomial GLMs for depressive symptoms (dep6)
# (a) Connectivity models (right/sad; left/angry)
# (b) LPP models (sad; angry)
# -------------------------------------------------------------------------


m_nb_conn_r_sad <- glm.nb(dep6 ~ z_conn_r_sad + z_age + sex + site + z_dep0 + z_home, data = std)
m_nb_conn_l_ang <- glm.nb(dep6 ~ z_conn_l_ang + z_age + sex + site + z_dep0 + z_home, data = std)


m_nb_lpp_sad <- glm.nb(dep6 ~ z_lpp_sad + z_age + sex + site + z_dep0 + z_home, data = std)
m_nb_lpp_ang <- glm.nb(dep6 ~ z_lpp_ang + z_age + sex + site + z_dep0 + z_home, data = std)


# Quick overdispersion ratio (Pearson) — should be ≈1 for a well-fit NB model
od_ratio <- function(m) sum(residuals(m, type = "pearson")^2) / m$df.residual


# Tidy summaries: Wald SEs + 95% Wald CI (profiled CI available via confint())
sum_nb <- function(m, label){
tibble(model = label,
overdispersion_ratio = od_ratio(m)) %>%
left_join(
tidy(m, conf.int = TRUE, conf.level = 0.95, exponentiate = FALSE),
by = character()
)