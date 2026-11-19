# =============================================================================
# 02_subsegment_data.R
# Written by Michaela Alksne with assistance from Claude Code.
#
# Subsegment counts and detection probabilities for spatial (integrated)
# models. No density is estimated here. Run after 01_cruise_density.R, which
# fits the detection functions this script uses.
#
# Uses ALL on-effort segments and sightings (on and off transect).
#
# Subsegments: each effort segment is split into ceiling(length / 10 km)
# pieces of equal length. Each sighting is assigned to a piece by projecting
# its position onto the segment's start-end track.
#
# p_hat_group: probability of detecting a group within the truncation
# distance w on that piece, predicted from the species' detection function:
#   ss, swell     nearest weather record in data/CC_weather_*.csv to the
#                 piece's mid time (GMT). If none within 12 h, the median of
#                 that cruise's sightings; if none, the median of all pieces.
#                 Clamped to the range in the species' detection function data.
#   f_obs_height  the cruise's observer height class.
#   size          the species' mean group size in the detection function data.
#
# Sightings beyond w are left out of the counts and the sighting file.
#
# Output, one pair of files per identified species in
# output/subsegment_data_<years>/:
#   <SP>_subsegment_data_<years>.csv   one row per subsegment
#   <SP>_sighting_data_<years>.csv     one row per sighting
#
# To run: from inside this folder,  Rscript 02_subsegment_data.R
# =============================================================================

source("load_data.R")   # constants, effort_all, sightings_all

SUBSEG_MAX_KM  <- 10
WEATHER_MAX_H  <- 12

fits_file <- out_name("detection_functions", "rds")
if (!file.exists(fits_file)) stop("Run 01_cruise_density.R first (needs ", fits_file, ")")
fits <- readRDS(fits_file)

wx_file <- list.files(data_path, pattern = "^CC_weather_.*\\.csv$", full.names = TRUE)
if (length(wx_file) != 1) stop("data/ must hold exactly one CC_weather_<years>.csv")

eff <- effort_all
title_season <- function(x) tools::toTitleCase(tolower(x))

# ── Split effort segments into subsegments of <= 10 km ─────────────────────────
eff$n_pieces <- pmax(1L, as.integer(ceiling(eff$SegmentLength_km / SUBSEG_MAX_KM)))
k   <- sequence(eff$n_pieces)
seg <- eff[rep(seq_len(nrow(eff)), eff$n_pieces), ]
fm  <- (k - 0.5) / seg$n_pieces
t0  <- as.POSIXct(seg$StartDateTimeLocal, tz = "UTC")
t1  <- as.POSIXct(seg$EndDateTimeLocal, tz = "UTC")
t_mid_local <- t0 + fm * as.numeric(difftime(t1, t0, units = "secs"))

subseg <- data.frame(
  Cruise           = seg$Cruise,
  SubSegID         = paste0(seg$SegmentID, "_", k),
  Season           = title_season(seg$Season),
  Year             = seg$Year,
  subseg_time      = format(t_mid_local, "%Y-%m-%d %H:%M:%S"),
  Lat              = seg$StartLat + fm * (seg$EndLat - seg$StartLat),
  Lon              = seg$StartLon + fm * (seg$EndLon - seg$StartLon),
  SegmentLength_km = seg$SegmentLength_km / seg$n_pieces,
  stringsAsFactors = FALSE)
t_mid_gmt <- t_mid_local - seg$UTC_offset_h * 3600
message(nrow(eff), " effort segments split into ", nrow(subseg), " subsegments")

# ── Sea state and swell on each subsegment ─────────────────────────────────────
wx <- read.csv(wx_file, stringsAsFactors = FALSE)
wx$t <- as.POSIXct(wx$DateTime_GMT, format = "%d-%b-%Y %H:%M:%S", tz = "UTC")
wx <- wx[!is.na(wx$t) & !is.na(wx$Beaufort) & !is.na(wx$Swell_ft), ]
wx <- wx[order(wx$t), ]
i  <- findInterval(as.numeric(t_mid_gmt), as.numeric(wx$t))
lo <- pmax(1, i); hi <- pmin(nrow(wx), i + 1)
near <- ifelse(abs(as.numeric(t_mid_gmt) - as.numeric(wx$t[lo])) <=
               abs(as.numeric(wx$t[hi]) - as.numeric(t_mid_gmt)), lo, hi)
gap_h <- abs(as.numeric(difftime(t_mid_gmt, wx$t[near], units = "hours")))
ok <- gap_h <= WEATHER_MAX_H
subseg$ss    <- ifelse(ok, wx$Beaufort[near], NA)
subseg$swell <- ifelse(ok, wx$Swell_ft[near], NA)

cruise_wx <- sightings_all %>% group_by(Cruise) %>%
  summarise(ss_c = median(Bft, na.rm = TRUE), swell_c = median(Swell_ft_, na.rm = TRUE), .groups = "drop")
subseg <- subseg %>% left_join(cruise_wx, by = "Cruise") %>%
  mutate(ss = ifelse(is.na(ss), ss_c, ss), swell = ifelse(is.na(swell), swell_c, swell)) %>%
  select(-ss_c, -swell_c)
n_fill <- sum(is.na(subseg$ss) | is.na(subseg$swell))
subseg$ss[is.na(subseg$ss)]       <- median(subseg$ss, na.rm = TRUE)
subseg$swell[is.na(subseg$swell)] <- median(subseg$swell, na.rm = TRUE)
message("Weather: ", sum(ok), " subsegments matched within ", WEATHER_MAX_H, " h, ",
        sum(!ok) - n_fill, " from cruise sightings, ", n_fill, " from the overall median")

# ── Observer height class per cruise ───────────────────────────────────────────
cruise_oh <- sightings_all %>% filter(!is.na(f_obs_height)) %>%
  group_by(Cruise) %>% summarise(f_obs_height = first(f_obs_height), .groups = "drop")
subseg <- subseg %>% left_join(cruise_oh, by = "Cruise")
mode_oh <- names(which.max(table(subseg$f_obs_height)))
subseg$f_obs_height[is.na(subseg$f_obs_height)] <- mode_oh
subseg$f_obs_height <- factor(subseg$f_obs_height, levels = c("A", "B", "C"))

# ── Assign each sighting to a subsegment ───────────────────────────────────────
sig <- sightings_all
si  <- match(sig$segID_ON_Effort, eff$SegmentID)
lat0 <- (eff$StartLat[si] + eff$EndLat[si]) / 2
kx   <- 111.32 * cos(lat0 * pi / 180); ky <- 110.57
dx <- (eff$EndLon[si] - eff$StartLon[si]) * kx
dy <- (eff$EndLat[si] - eff$StartLat[si]) * ky
px <- (sig$DecLong - eff$StartLon[si]) * kx
py <- (sig$DecLat  - eff$StartLat[si]) * ky
frac <- ifelse(dx^2 + dy^2 > 0, (px * dx + py * dy) / (dx^2 + dy^2), 0)
frac <- pmin(1, pmax(0, frac))
n_pc <- eff$n_pieces[si]
sig$SubSegID <- ifelse(is.na(si), NA,
                       paste0(sig$segID_ON_Effort, "_", pmin(n_pc, pmax(1L, floor(frac * n_pc) + 1L))))

# ── Per species ────────────────────────────────────────────────────────────────
SEG_SP  <- setdiff(names(SP_NAMES), c("ULW", "DSP"))   # identified species only
out_dir <- file.path(out_path, paste0("subsegment_data_", SPAN))
dir.create(out_dir, showWarnings = FALSE)

for (sp in SEG_SP) {
  ddf <- fits[[sp]]$ddf
  w   <- ddf$meta.data$width

  nd <- subseg
  for (v in c("ss", "swell")) if (v %in% names(ddf$data))      # no extrapolation
    nd[[v]] <- pmin(max(ddf$data[[v]]), pmax(min(ddf$data[[v]]), nd[[v]]))
  nd$size     <- mean(ddf$data$size)
  nd$distance <- 0
  p_hat <- as.numeric(predict(ddf, newdata = nd)$fitted)

  obs <- sig %>% filter(Species1 == sp, !is.na(SubSegID), !is.na(perp_dist_m), perp_dist_m <= w)
  counts <- obs %>% count(SubSegID, name = "num_groups_observed")

  sub_out <- subseg %>%
    mutate(p_hat_group = p_hat) %>%
    left_join(counts, by = "SubSegID") %>%
    mutate(num_groups_observed = ifelse(is.na(num_groups_observed), 0L, num_groups_observed),
           area_km2 = 2 * (w / 1000) * SegmentLength_km,
           w_m      = w) %>%
    select(SubSegID, Season, Year, subseg_time, Lat, Lon, SegmentLength_km,
           num_groups_observed, p_hat_group, area_km2, w_m)

  sig_out <- obs %>%
    transmute(SubSegID, Season = title_season(Season), Year = as.integer(substr(Date_Time_Local_, 1, 4)),
              Lat = DecLat, Lon = DecLong, group_size = Best, StartDateTime = Date_Time_Local_)

  write.csv(sub_out, file.path(out_dir, paste0(sp, "_subsegment_data_", SPAN, ".csv")), row.names = FALSE)
  write.csv(sig_out, file.path(out_dir, paste0(sp, "_sighting_data_", SPAN, ".csv")),   row.names = FALSE)
  message(sp, ": ", nrow(sig_out), " sightings within ", w, " m on ",
          sum(sub_out$num_groups_observed > 0), " subsegments; p_hat ",
          round(min(p_hat), 3), "-", round(max(p_hat), 3))
}
message("Written: ", length(SEG_SP), " species in ", out_dir)
