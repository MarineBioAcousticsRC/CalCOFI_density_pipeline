# CalCOFI cetacean density pipeline

Turns the CalCOFI visual survey data (`MarineBioAcousticsRC/CalCOFI_visual_survey_data_2004_2025`) into:

1. density estimates for each cruise (`01`);
2. counts and detection probabilities for each 10-km subsegment, for spatial models (`02`).

## Run

From inside this folder:

    Rscript 01_cruise_density.R
    Rscript 02_subsegment_data.R

`02` uses the detection functions fitted by `01`. Packages: Distance, dplyr.

## Files

| File | Does |
|---|---|
| `01_cruise_density.R` | Fits the detection functions and estimates density per cruise. |
| `02_subsegment_data.R` | Splits effort into pieces of 10 km or less; counts sightings and predicts detection probability on each. |
| `load_data.R` | Settings, and loads the effort and sightings. Used by both scripts. |
| `effort_segment_rule.R` | Which effort segments are on transect (used by `01`). |
| `data/CalCOFI_cetacean_effort_segments_<years>.csv` | Effort segments, from the data repo. |
| `data/CalCOFI_cetacean_sightings_on_effort_<years>.csv` | Sightings, from the data repo. |
| `data/CC_weather_<years>.csv` | Sea state and swell log (GMT), used by `02`. |
| `data/distance_summary.csv` | Detection function model for each species. |
| `data/det_func_tables_all_species.rds` | Model selection tables (reference only). |
| `data/CalCOFIStationOrder_Southern.csv` | Station positions. |
| `output/` | Results. File names end in the year span, e.g. `_2004-2025`. |

## 01: cruise density

Uses on-transect effort and sightings only, as in the density paper:
- effort: TransectFlag ON, at least 1 km long, inside the study area, not on the extra northern lines;
- sightings: on effort and on transect, on a kept segment, within the truncation distance.

Method:
- `ds()` refits each species' model in `distance_summary.csv` to all years in `data/`. Adding a year therefore changes earlier years slightly.
- `dht2()` estimates density per cruise. Each cruise is a stratum and each survey day is a sample. Study area: 238,494 km².
- g(0) (Barlow & Forney 2007): 0.921 large whales, 0.856 dolphins, 0.822 Dall's porpoise. For common dolphins it is 0.856 for groups of 20 or fewer and 0.970 for larger groups.
- 95% CI: log-normal. The CV combines encounter rate, detection function and group size.
- Unidentified large whales (ULW) and unidentified common dolphins (DSP) are not pro-rated; they are reported as their own categories.

Output:
- `cruise_density_estimates_<years>.csv`: one row per species and cruise.
- `detection_function_summary_<years>.csv`: model, sightings, AIC and mean detection probability per species.
- `detection_functions_<years>.rds` and `.pdf`: the fitted detection functions.

| Column | Meaning |
|---|---|
| Species, Species_name | Species code and name |
| Cruise, Year, Season | Winter Dec–Feb, Spring Mar–May, Summer Jun–Aug, Fall Sep–Nov |
| n_days, L_km | Survey days and km of effort |
| n | Sightings |
| D, se, cv | Density (animals per 1,000 km²), standard error, CV |
| cv_er, cv_df, cv_size | Parts of the CV |
| lcl, ucl | 95% CI for D |
| N, N_lcl, N_ucl | Abundance in the study area and 95% CI |

D is the number of animals seen, corrected for detection probability and g(0), divided by the area searched (2 × truncation distance × km of effort). If a species was not seen on a cruise, D = 0 and there is no CI.

These are single-cruise estimates. They will not match the paper, which uses bootstrap means and a GAM.

## 02: subsegment data

Uses all on-effort segments and sightings, on and off transect. No density is estimated.

Method:
- Each segment is split into equal pieces of 10 km or less. Each sighting goes to the piece nearest its position.
- Sightings beyond the truncation distance are left out.
- `p_hat_group` is the probability of detecting a group on that piece, from the species' detection function in `01`:
  - sea state and swell: nearest record in the weather log to the piece's mid time; if none within 12 h, the median of that cruise's sightings. Clamped to the range the detection function was fitted to.
  - observer height: the cruise's observer height class.
  - group size: the species' mean group size.

Output: two files per species (BM, BP, ER, MN, DD, DC, LO, GG, TT, PD) in `output/subsegment_data_<years>/`.

`<SP>_subsegment_data_<years>.csv`, one row per subsegment:

| Column | Meaning |
|---|---|
| SubSegID | `{SegmentID}_{piece}` |
| Season, Year | Season and year |
| subseg_time | Local time at the midpoint |
| Lat, Lon | Midpoint |
| SegmentLength_km | Length |
| num_groups_observed | Groups sighted within the truncation distance |
| p_hat_group | Detection probability |
| area_km2 | Strip area, 2 × w × length |
| w_m | Truncation distance (m) |

`<SP>_sighting_data_<years>.csv`, one row per sighting:

| Column | Meaning |
|---|---|
| SubSegID | Subsegment |
| Season, Year | Season and year |
| Lat, Lon | Sighting position |
| group_size | Best group size estimate |
| StartDateTime | Local time |

## Adding a new year

1. Add the new cruises with the CountCOFI pipeline (`MarineBioAcousticsRC/CountCOFI_pipeline`, steps 03 and 04). Step 04 writes the two CSVs with the new year span, e.g. `_2004-2027`.
2. Replace the two CSVs in `data/` with the new ones, and the weather log with one covering the new cruises. The scripts stop if there is more than one of each.
3. Run `01` and `02`.
4. Check:
   - the detection function plots look sensible;
   - sightings per species went up by about what the new cruises added.
5. To change a species' model, edit its row in `data/distance_summary.csv`.

A few old cruise labels are renamed in `load_data.R` (`cruise_recode`). New cruises need no entry.
