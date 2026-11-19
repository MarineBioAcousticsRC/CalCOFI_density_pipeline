# =============================================================================
# load_data.R
#
# Shared by 01_cruise_density.R and 02_subsegment_data.R: constants, the
# on-effort, on-transect effort and sightings filtered as in the CalCOFI
# cetacean density paper (effort, sightings; used by 01), and all on-effort
# effort and sightings (effort_all, sightings_all; used by 02).
# Run from inside this folder.
# =============================================================================

suppressMessages({
  library(Distance)
  library(dplyr)
})

# ── Paths ──────────────────────────────────────────────────────────────────────
# Everything lives in this folder. Run the scripts from inside it.
pipe_path <- "."
data_path <- file.path(pipe_path, "data")
rule_file <- file.path(pipe_path, "effort_segment_rule.R")
out_path  <- file.path(pipe_path, "output")
dir.create(out_path, recursive = TRUE, showWarnings = FALSE)

# ── Constants (same as the bootstrap analysis) ─────────────────────────────────
SURVEY_AREA_KM2 <- 238494   # southern CalCOFI study area
SEASON_LEVELS   <- c("Winter", "Spring", "Summer", "Fall")

# Trackline detection probability g(0), Barlow & Forney (2007)
G0_SP <- c(BM = 0.921, BP = 0.921, ER = 0.921, MN = 0.921, ULW = 0.921,
           DC = 0.856, DD = 0.856, DSP = 0.856, GG = 0.856, LO = 0.856, TT = 0.856,
           PD = 0.822)
G0_LARGE_GROUP_SP    <- c("DC", "DD", "DSP")
G0_LARGE_GROUP       <- 0.970
LARGE_GROUP_MIN_SIZE <- 21

SP_NAMES <- c(BM = "Blue whale", BP = "Fin whale", ER = "Gray whale", MN = "Humpback whale",
              ULW = "Unidentified large whale",
              DD = "Short-beaked common dolphin", DC = "Long-beaked common dolphin",
              DSP = "Unidentified common dolphin", LO = "Pacific white-sided dolphin",
              GG = "Risso's dolphin", TT = "Bottlenose dolphin", PD = "Dall's porpoise")

cruise_recode <- c(
  "CC2007-03" = "CC2007-04", "CC2007-06" = "CC2007-07",
  "CC2010-07" = "CC2010-08", "CC2010-10" = "CC2010-11",
  "CC2011-07" = "CC2011-08", "CC2012-01" = "CC2012-02",
  "CC2014-01" = "CC2014-02", "CC2014-03" = "CC2014-04",
  "CC2015-10" = "CC2015-11", "CC2017-03" = "CC2017-04"
)

# ── Effort (same filters as the bootstrap analysis, 01_load_data.R) ────────────
stations <- read.csv(file.path(data_path, "CalCOFIStationOrder_Southern.csv"))
in_study_area <- function(lon, lat)
  as.numeric(lon) >= min(stations$Lon) & as.numeric(lon) <= max(stations$Lon) &
  as.numeric(lat) >= min(stations$Lat) & as.numeric(lat) <= max(stations$Lat)

source(rule_file)   # MIN_SEGMENT_KM, north_of_main_grid()

# ── Input files ────────────────────────────────────────────────────────────────
# data/ must hold the two CSVs of the CalCOFI cetacean data release, one of each:
# CalCOFI_cetacean_effort_segments_<first year>-<last year>.csv and
# CalCOFI_cetacean_sightings_on_effort_<first year>-<last year>.csv.
# The year span in the names is used to label the outputs.
find_input <- function(stem) {
  f <- list.files(data_path, pattern = paste0("^", stem, "_\\d{4}-\\d{4}\\.csv$"))
  if (length(f) != 1) stop("data/ must hold exactly one ", stem, "_<years>.csv (found ",
                           length(f), ": ", paste(f, collapse = ", "), ")")
  file.path(data_path, f)
}
seg_file <- find_input("CalCOFI_cetacean_effort_segments")
sig_file <- find_input("CalCOFI_cetacean_sightings_on_effort")
span_of  <- function(f) sub("^.*_(\\d{4}-\\d{4})\\.csv$", "\\1", basename(f))
SPAN     <- span_of(seg_file)
if (span_of(sig_file) != SPAN) stop("The segments and sightings files cover different years: ",
                                    basename(seg_file), ", ", basename(sig_file))
out_name <- function(stem, ext = "csv") file.path(out_path, paste0(stem, "_", SPAN, ".", ext))
message("Input: ", basename(seg_file), ", ", basename(sig_file), " (outputs labelled ", SPAN, ")")

# All on-effort segments and sightings, unfiltered (used by 02)
effort_all <- read.csv(seg_file, na.strings = "", stringsAsFactors = FALSE) %>%
  mutate(Cruise = ifelse(Cruise %in% names(cruise_recode), cruise_recode[Cruise], Cruise))
sightings_all <- read.csv(sig_file, na.strings = "", stringsAsFactors = FALSE) %>%
  mutate(Cruise = ifelse(Cruise %in% names(cruise_recode), cruise_recode[Cruise], Cruise),
         Species1     = toupper(Species1),
         f_obs_height = factor(ifelse(ObsHeight_m_ <= 9, "A", ifelse(ObsHeight_m_ <= 12, "B", "C")),
                               levels = c("A", "B", "C")))

# On transect only (used by 01)
effort <- effort_all %>%
  filter(TransectFlag == "ON", SegmentLength_km >= MIN_SEGMENT_KM) %>%
  mutate(Date    = as.Date(StartDateTimeLocal),
         mid_lat = (StartLat + EndLat) / 2,
         mid_lon = (StartLon + EndLon) / 2) %>%
  filter(in_study_area(mid_lon, mid_lat))
effort <- effort[!north_of_main_grid(effort$mid_lat, effort$mid_lon, stations), ]

# dht2 sample table: one row per survey day (the sampling unit), stratified by cruise
transects <- effort %>%
  group_by(Region.Label = Cruise, Date) %>%
  summarise(Effort = sum(SegmentLength_km, na.rm = TRUE), .groups = "drop") %>%
  mutate(Sample.Label = paste(Region.Label, Date), Area = SURVEY_AREA_KM2)
all_cruises <- sort(unique(transects$Region.Label))

month <- as.integer(sub(".*-(\\d+)$", "\\1", all_cruises))
cruise_meta <- data.frame(
  Cruise = all_cruises,
  Year   = as.integer(substr(sub("^CC", "", all_cruises), 1, 4)),
  Season = factor(ifelse(month %in% c(12, 1, 2), "Winter", ifelse(month %in% 3:5, "Spring",
           ifelse(month %in% 6:8, "Summer", "Fall"))), levels = SEASON_LEVELS),
  n_days = as.integer(table(transects$Region.Label)[all_cruises]),
  L_km   = as.numeric(tapply(transects$Effort, transects$Region.Label, sum)[all_cruises]),
  stringsAsFactors = FALSE)
message(nrow(transects), " survey days across ", length(all_cruises), " cruises")

# ── Sightings (same filters as 01_load_data.R) ─────────────────────────────────
sightings <- sightings_all %>%
  filter(OriginalEffortFlag_ON_OFF_ == "ON", OriginalTransect_ON_OFF_ == "ON") %>%
  filter(segID_ON_Effort %in% effort$SegmentID) %>%
  filter(!is.na(perp_dist_m), !is.na(Best), !is.na(Bft)) %>%
  mutate(Date = as.Date(Date_Time_Local_))

# ── Selected detection function specifications ─────────────────────────────────
spec <- read.csv(file.path(data_path, "distance_summary.csv"), stringsAsFactors = FALSE)

