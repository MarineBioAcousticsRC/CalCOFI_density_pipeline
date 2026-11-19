# CalCOFI cetacean density pipeline

Turns the CalCOFI visual survey data (`MarineBioAcousticsRC/CalCOFI_visual_survey_data_2004_2025`) into density estimates for each cruise and each 10-km segment. There is no bootstrap.

## Run

From inside this folder:

    Rscript 01_cruise_density.R
    Rscript 02_segment_density.R

`02` uses the detection functions fitted by `01`. Packages: Distance, dplyr.

## Files

| File | Does |
|---|---|
| `01_cruise_density.R` | Fits the detection functions and estimates density per cruise. |
| `02_segment_density.R` | Splits effort into pieces of 10 km or less and estimates density on each. |
| `load_data.R` | Settings, and loads and filters the effort and sightings. Used by both scripts. |
| `effort_segment_rule.R` | Which effort segments are kept. |
| `data/CalCOFI_cetacean_effort_segments_<years>.csv` | Effort segments, from the data repo. |
| `data/CalCOFI_cetacean_sightings_on_effort_<years>.csv` | Sightings, from the data repo. |
| `data/distance_summary.csv` | Detection function model for each species. |
| `data/det_func_tables_all_species.rds` | Model selection tables (reference only). |
| `data/CalCOFIStationOrder_Southern.csv` | Station positions. |
| `output/` | Results. File names end in the year span, e.g. `_2004-2025`. |

## What is kept

- Effort: on effort, TransectFlag ON, at least 1 km long, inside the study area, not on the extra northern lines.
- Sightings: on effort, on transect, on a kept segment, within the truncation distance.

## Method

**Cruise level (`01`)**
- `ds()` refits each species' model in `distance_summary.csv` to all years in `data/`. Adding a year therefore changes earlier years slightly.
- `dht2()` estimates density per cruise. Each cruise is a stratum and each survey day is a sample. Study area: 238,494 km².
- g(0) (Barlow & Forney 2007): 0.921 large whales, 0.856 dolphins, 0.822 Dall's porpoise. For common dolphins it is 0.856 for groups of 20 or fewer and 0.970 for larger groups.
- 95% CI: log-normal. The CV combines encounter rate, detection function and group size.
- Unidentified large whales (ULW) and unidentified common dolphins (DSP) are not pro-rated. They are reported as their own categories at the cruise level and left out at the 10-km level.

**10-km level (`02`)**
- Each segment is split into equal pieces of 10 km or less. Each sighting goes to the piece nearest its position.
- For each piece: N = Σ group size / (detection probability × g(0)), and D = N / (2 × w × length).
- The length-weighted mean of D over a cruise equals that cruise's D from `01`.
- No CI per piece.

## Output

`01` writes:
- `cruise_density_estimates_<years>.csv`: one row per species and cruise.
- `detection_function_summary_<years>.csv`: model, sightings, AIC and mean detection probability per species.
- `detection_functions_<years>.rds` and `.pdf`: the fitted detection functions.

Columns of `cruise_density_estimates_<years>.csv`:

| Column | Meaning |
|---|---|
| Species, Species_name | Species code and name |
| Cruise, Year, Season | Winter Dec–Feb, Spring Mar–May, Summer Jun–Aug, Fall Sep–Nov |
| n_days, L_km | Survey days and km of effort |
| n | Sightings |
| D, se, cv | Density per 1,000 km², standard error, CV |
| cv_er, cv_df, cv_size | Parts of the CV |
| lcl, ucl | 95% CI for D |
| N, N_lcl, N_ucl | Abundance in the study area and 95% CI |

If a species was not seen on a cruise, D = 0 and there is no CI.

`02` writes one file per species to `output/segment_density_<years>/<SP>_segment_density_<years>.csv` (BM, BP, ER, MN, DD, DC, LO, GG, TT, PD):

| Column | Meaning |
|---|---|
| Species, Species_name | Species code and name |
| Cruise, Year, Season, Date | Cruise and date |
| SegmentID, SubSegID | Effort segment and piece (`{SegmentID}_{piece}`) |
| Lat, Lon | Midpoint |
| StartLat, StartLon, EndLat, EndLon | Ends |
| MidDateTimeLocal | Time at the midpoint |
| SegmentLength_km | Length |
| w_m, area_km2 | Truncation distance (m) and strip area (km²) |
| n_groups, n_individuals | Groups and animals sighted |
| N_hat | Animals in the strip, corrected for detection and g(0) |
| density_per_km2, density_per_1000km2 | Density |

These are single-cruise estimates. They will not match the paper, which uses bootstrap means and a GAM.

## Adding a new year

1. Add the new cruises with the CountCOFI pipeline (`MarineBioAcousticsRC/CountCOFI_pipeline`, steps 03 and 04). Step 04 writes the two CSVs with the new year span, e.g. `_2004-2027`.
2. Replace the two CSVs in `data/` with the new ones. The scripts stop if there is more than one of each.
3. Run `01` and `02`.
4. Check:
   - the detection function plots look sensible;
   - sightings per species went up by about what the new cruises added;
   - for each cruise, the length-weighted mean 10-km density equals the cruise D.
5. To change a species' model, edit its row in `data/distance_summary.csv`.

A few old cruise labels are renamed in `load_data.R` (`cruise_recode`). New cruises need no entry.
