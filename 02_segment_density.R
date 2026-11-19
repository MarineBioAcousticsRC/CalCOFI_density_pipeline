# =============================================================================
# 02_segment_density.R
# Written by Michaela Alksne with assistance from Claude Code.
#
# Density per 10-km subsegment, for spatial modelling. Run after
# 01_cruise_density.R, which fits the detection functions this script uses
# (output/detection_functions.rds).
#
# Subsegments: each on-effort, on-transect effort segment is split into
# ceiling(length / 10 km) pieces of equal length (so every piece is <= 10 km),
# as in the Ch4 subsegment data. Each sighting is assigned to a piece by
# projecting its position onto the segment's start-end track.
#
# Density on subsegment j (Horvitz-Thompson, same estimator as the cruise
# densities):
#
#   N_hat_j = sum_i  s_i / (p_i * g0_i)     estimated animals in the covered strip
#   D_j     = N_hat_j / (2 * w * L_j)
#
# with s_i group size, p_i the probability of detecting sighting i within the
# truncation distance w (from the fitted detection function, given its
# covariates), g0_i trackline detection probability (common dolphins: 0.970
# for groups > 20), and L_j the subsegment length. The length-weighted mean of
# D_j over a cruise equals that cruise's density in cruise_density_estimates.csv.
#
# Only identified species: unidentified large whales (ULW) and unidentified
# common dolphins (DSP) are left out (they are not pro-rated to species either).
#
# Output (out_path):
#   segment_density_<years>/<SP>_segment_density_<years>.csv   one file per species, one row per subsegment
#
# To run: from inside this folder,  Rscript 02_segment_density.R
# =============================================================================

source("load_data.R")   # constants, effort, sightings, model specifications

SUBSEG_MAX_KM <- 10

fits_file <- out_name("detection_functions", "rds")
if (!file.exists(fits_file)) stop("Run 01_cruise_density.R first (needs ", fits_file, ")")
fits <- readRDS(fits_file)

# ── Split effort segments into subsegments of <= 10 km ─────────────────────────
effort$n_pieces <- pmax(1L, as.integer(ceiling(effort$SegmentLength_km / SUBSEG_MAX_KM)))
k    <- sequence(effort$n_pieces)                     # piece number within its segment
seg  <- effort[rep(seq_len(nrow(effort)), effort$n_pieces), ]
f0   <- (k - 1) / seg$n_pieces; f1 <- k / seg$n_pieces; fm <- (k - 0.5) / seg$n_pieces
t0   <- as.POSIXct(seg$StartDateTimeLocal, tz = "UTC"); t1 <- as.POSIXct(seg$EndDateTimeLocal, tz = "UTC")

subseg <- data.frame(
  Cruise           = seg$Cruise,
  Date             = seg$Date,
  SegmentID        = seg$SegmentID,
  SubSegID         = paste0(seg$SegmentID, "_", k),
  piece            = k,
  StartLat         = seg$StartLat + f0 * (seg$EndLat - seg$StartLat),
  StartLon         = seg$StartLon + f0 * (seg$EndLon - seg$StartLon),
  EndLat           = seg$StartLat + f1 * (seg$EndLat - seg$StartLat),
  EndLon           = seg$StartLon + f1 * (seg$EndLon - seg$StartLon),
  Lat              = seg$StartLat + fm * (seg$EndLat - seg$StartLat),   # midpoint
  Lon              = seg$StartLon + fm * (seg$EndLon - seg$StartLon),
  MidDateTimeLocal = format(t0 + fm * as.numeric(difftime(t1, t0, units = "secs")), "%Y-%m-%d %H:%M:%S"),
  SegmentLength_km = seg$SegmentLength_km / seg$n_pieces,
  stringsAsFactors = FALSE)
subseg <- merge(subseg, cruise_meta[, c("Cruise", "Year", "Season")], by = "Cruise")
message(nrow(effort), " effort segments split into ", nrow(subseg), " subsegments")

# ── Assign each sighting to a subsegment ───────────────────────────────────────
# fraction along its segment's start-end track (flat-earth km; segments are short)
si  <- match(sightings$segID_ON_Effort, effort$SegmentID)
lat0 <- (effort$StartLat[si] + effort$EndLat[si]) / 2
kx   <- 111.32 * cos(lat0 * pi / 180); ky <- 110.57
dx <- (effort$EndLon[si] - effort$StartLon[si]) * kx
dy <- (effort$EndLat[si] - effort$StartLat[si]) * ky
px <- (sightings$DecLong - effort$StartLon[si]) * kx
py <- (sightings$DecLat  - effort$StartLat[si]) * ky
frac <- ifelse(dx^2 + dy^2 > 0, (px * dx + py * dy) / (dx^2 + dy^2), 0)
frac <- pmin(1, pmax(0, frac))
n_pc <- effort$n_pieces[si]
sightings$SubSegID <- paste0(sightings$segID_ON_Effort, "_",
                             pmin(n_pc, pmax(1L, floor(frac * n_pc) + 1L)))

# ── Per species: Horvitz-Thompson density on each subsegment ───────────────────
est <- list()
SEG_SP <- setdiff(names(SP_NAMES), c("ULW", "DSP"))   # identified species only
for (sp in SEG_SP) {
  ddf <- fits[[sp]]$ddf
  w   <- ddf$meta.data$width

  obs <- sightings %>%
    filter(Species1 == sp, perp_dist_m <= w) %>%
    transmute(SubSegID, distance = perp_dist_m, size = Best, ss = Bft,
              swell = Swell_ft_, f_obs_height) %>%
    as.data.frame()
  obs$p  <- as.numeric(predict(ddf, newdata = obs)$fitted)
  g0     <- if (sp %in% G0_LARGE_GROUP_SP)
              ifelse(obs$size >= LARGE_GROUP_MIN_SIZE, G0_LARGE_GROUP, G0_SP[[sp]])
            else rep(G0_SP[[sp]], nrow(obs))
  obs$N_hat <- obs$size / (obs$p * g0)

  agg <- obs %>%
    group_by(SubSegID) %>%
    summarise(n_groups = n(), n_individuals = sum(size), N_hat = sum(N_hat), .groups = "drop")

  out <- subseg %>%
    left_join(agg, by = "SubSegID") %>%
    mutate(n_groups      = ifelse(is.na(n_groups), 0L, n_groups),
           n_individuals = ifelse(is.na(n_individuals), 0, n_individuals),
           N_hat         = ifelse(is.na(N_hat), 0, N_hat),
           w_m           = w,
           area_km2      = 2 * (w / 1000) * SegmentLength_km,
           density_per_km2     = N_hat / area_km2,
           density_per_1000km2 = density_per_km2 * 1000)
  est[[sp]] <- data.frame(Species = sp, Species_name = SP_NAMES[[sp]], out)
  message(sp, ": ", nrow(obs), " sightings on ", sum(out$n_groups > 0), " subsegments")
}

# ── Output ─────────────────────────────────────────────────────────────────────
out <- do.call(rbind, est) %>%
  select(Species, Species_name, Cruise, Year, Season, Date, SegmentID, SubSegID,
         Lat, Lon, StartLat, StartLon, EndLat, EndLon, MidDateTimeLocal,
         SegmentLength_km, w_m, area_km2, n_groups, n_individuals, N_hat,
         density_per_km2, density_per_1000km2) %>%
  arrange(Species, Cruise, SegmentID, SubSegID)
rownames(out) <- NULL
seg_dir <- file.path(out_path, paste0("segment_density_", SPAN))
dir.create(seg_dir, showWarnings = FALSE)
for (sp in SEG_SP) {
  f <- file.path(seg_dir, paste0(sp, "_segment_density_", SPAN, ".csv"))
  write.csv(out[out$Species == sp, ], f, row.names = FALSE)
}
message("Written: ", length(SEG_SP), " files (one per species) in ", seg_dir)
