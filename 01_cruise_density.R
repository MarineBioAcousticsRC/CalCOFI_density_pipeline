# =============================================================================
# 01_cruise_density.R
# Written by Michaela Alksne with assistance from Claude Code.
#
# Cruise-level cetacean density and abundance for the southern CalCOFI grid,
# with analytic (non-bootstrap) uncertainty. One estimate per species per cruise.
#
# Everything is done with the Distance package:
#   ds()   refits each species' selected detection function (key function,
#          adjustments and covariates chosen for the CalCOFI density paper,
#          data/distance_summary.csv) to the current on-effort, on-transect
#          sightings
#   dht2() estimates density and abundance per cruise (cruise = stratum, survey
#          day = sample), with encounter-rate variance (Fewster et al. 2009, R2),
#          detection-function variance and group-size variance combined, and
#          log-normal 95% CIs with Satterthwaite df (Buckland et al. 2001).
#
# g(0) (Barlow & Forney 2007) enters dht2 as a multiplier with no variance.
# Common dolphins use 0.856 for groups of 20 or fewer and 0.970 for larger
# groups; dht2 takes one g(0) per species, so for those three codes the dht2
# estimate (with 0.856) is rescaled per cruise by the ratio of the
# group-size-specific to the single-g(0) Horvitz-Thompson sum (CV unchanged).
#
# Unidentified large whales (ULW) and unidentified common dolphins (DSP) are
# reported as their own categories and are not pro-rated to species.
#
# Output (out_path):
#   cruise_density_estimates.csv     one row per species x cruise
#   detection_function_summary.csv   refitted model per species (n, AIC, mean p)
#   detection_functions.rds          the fitted ds() objects (readRDS to reuse)
#   detection_functions.pdf          plot of each fitted detection function
#
# To run: from inside this folder,  Rscript 01_cruise_density.R
# =============================================================================

source("load_data.R")   # constants, effort, sightings, model specifications

# ── Per species: refit with ds(), estimate per cruise with dht2() ──────────────
est <- list(); df_summary <- list(); fits <- list()
for (sp in names(SP_NAMES)) {
  s_spec <- spec[spec$species == sp, ]
  w      <- s_spec$w

  obs <- sightings %>%
    filter(Species1 == sp, perp_dist_m <= w) %>%
    transmute(Region.Label = Cruise, Sample.Label = paste(Cruise, Date),
              distance = perp_dist_m, size = Best, ss = Bft, swell = Swell_ft_, f_obs_height) %>%
    as.data.frame()
  obs$object <- seq_len(nrow(obs))

  ds_args <- list(data = obs, truncation = w, key = s_spec$key, quiet = TRUE)
  if (nchar(s_spec$adjustment) > 0 && s_spec$nadj > 0) {
    ds_args$adjustment <- s_spec$adjustment; ds_args$nadj <- s_spec$nadj
  } else ds_args$adjustment <- NULL
  if (nchar(s_spec$covar) > 0) ds_args$formula <- as.formula(paste("~", s_spec$covar))
  fit <- suppressMessages(do.call(ds, ds_args))
  fits[[sp]] <- fit

  flat <- merge(transects, obs, by = c("Region.Label", "Sample.Label"), all.x = TRUE)
  res  <- dht2(fit, flatfile = flat, strat_formula = ~Region.Label,
               stratification = "geographical", er_est = "R2",
               convert_units = 0.001,            # distances in m, effort in km, area in km^2
               multipliers = list(creation = data.frame(rate = G0_SP[[sp]], SE = 0)))
  dens <- as.data.frame(attr(res, "density"))
  dens <- dens[dens$Region.Label != "Total", ]
  abun <- as.data.frame(res)
  abun <- abun[abun$Region.Label != "Total", ]

  out <- data.frame(
    Cruise = dens$Region.Label, n = abun$n,
    D = dens$Density * 1000, se = dens$Density_se * 1000, cv = dens$Density_CV,
    cv_er = abun$ER_CV, cv_df = abun$df_CV, cv_size = abun$group_CV,
    lcl = dens$LCI * 1000, ucl = dens$UCI * 1000,
    N = abun$Abundance, N_lcl = abun$LCI, N_ucl = abun$UCI)

  # group-size-specific g(0) for common dolphins (rescales estimate and CI, CV unchanged)
  if (sp %in% G0_LARGE_GROUP_SP) {
    p   <- predict(fit$ddf)$fitted
    g0i <- ifelse(obs$size >= LARGE_GROUP_MIN_SIZE, G0_LARGE_GROUP, G0_SP[[sp]])
    ht_g0   <- tapply(obs$size / (p * g0i), obs$Region.Label, sum)
    ht_flat <- tapply(obs$size / (p * G0_SP[[sp]]), obs$Region.Label, sum)
    ratio <- ifelse(out$Cruise %in% names(ht_g0), (ht_g0 / ht_flat)[out$Cruise], 1)
    cols  <- c("D", "se", "lcl", "ucl", "N", "N_lcl", "N_ucl")
    out[cols] <- out[cols] * ratio
  }

  est[[sp]] <- merge(data.frame(Species = sp, Species_name = SP_NAMES[[sp]], cruise_meta),
                     out, by = "Cruise")
  df_summary[[sp]] <- data.frame(
    Species = sp, w = w, n = nrow(fit$ddf$data), key = s_spec$key,
    adjustment = ifelse(is.null(ds_args$adjustment), "", ds_args$adjustment),
    nadj = ifelse(is.null(ds_args$nadj), 0, ds_args$nadj), covariates = s_spec$covar,
    AIC = AIC(fit)$AIC, mean_p = summary(fit)$ds$average.p)
  message(sp, ": ", nrow(obs), " sightings within w = ", w, " m")
}

# ── Output ─────────────────────────────────────────────────────────────────────
out <- do.call(rbind, est) %>%
  select(Species, Species_name, Cruise, Year, Season, n_days, L_km, n,
         D, se, cv, cv_er, cv_df, cv_size, lcl, ucl, N, N_lcl, N_ucl) %>%
  arrange(Species, Cruise)
rownames(out) <- NULL
write.csv(out, out_name("cruise_density_estimates"), row.names = FALSE)
write.csv(do.call(rbind, df_summary), out_name("detection_function_summary"),
          row.names = FALSE)

# Fitted detection functions: the ds() objects, and a plot of each
saveRDS(fits, out_name("detection_functions", "rds"))
pdf(out_name("detection_functions", "pdf"), width = 7, height = 5)
for (sp in names(fits)) plot(fits[[sp]], main = paste0(SP_NAMES[[sp]], " (", sp, ")"))
invisible(dev.off())
message("Written to: ", out_path)
