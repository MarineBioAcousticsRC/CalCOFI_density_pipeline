# =============================================================================
# effort_segment_rule.R
#
# THE single definition of which effort segments are used in this analysis.
# Every script that touches effort (density estimation, effort maps, effort
# tables) must source this file and call select_effort_segments() rather than
# writing its own filter, so all of them use exactly the same segments.
#
# A segment is kept if ALL of:
#   1. SegmentLength_km >= MIN_SEGMENT_KM (1 km). Shorter segments are
#      near-instantaneous effort/transect-flag toggles, not real coverage.
#   2. Segment midpoint inside the study area (bounding box of the southern
#      CalCOFI stations).
#   3. The segment runs ALONG a CalCOFI line, outbound or inbound:
#        - both endpoints within ON_LINE_DIST_KM (10 km) of the SAME standard
#          line (the polyline through that line's stations), and
#        - segment heading within ON_LINE_TOL_DEG (15 deg) of that line's
#          bearing. Crossing a line at an angle does not count.
#
# TransectFlag is NOT used to decide what is kept. Some segments flagged OFF
# run along a line (mis-flagged; heavily 2006-2007) and are kept; some flagged
# ON do not run along a line (end-of-line legs, nearshore transits) and are
# dropped. The flag is carried through only so re-flagged segments can be
# reported.
#
# All segments in the effort file are on-effort (two observers searching).
#
# Northern lines: CalCOFI also samples additional lines north of the six main
# lines, in winter and spring only. That effort is real on-transect effort
# (TransectFlag stays ON in the spreadsheets) but is not used in this analysis;
# it is excluded automatically because it does not run along a main line.
# north_of_main_grid flags it: segment midpoint more than ON_LINE_DIST_KM beyond
# line 76.7 (the northernmost main line), on the side away from the grid.
#
# Standard lines = lines with >= 5 stations in CalCOFIStationOrder_Southern.csv
# (76.7, 80, 83.3, 86.7, 90, 93.3); single-station SCCOOS/ROS entries ignored.
#
# Usage:
#   source("effort_segment_rule.R")
#   segs   <- classify_effort_segments(effort_raw, stations)  # all segments + keep flag
#   effort <- segs[segs$keep, ]                               # or select_effort_segments()
# =============================================================================

MIN_SEGMENT_KM  <- 1
ON_LINE_DIST_KM <- 10
ON_LINE_TOL_DEG <- 15

# Flat-earth km offsets are fine at these scales (segments < 100 km).
.km_xy <- function(lat, lon, lat0) {
  cbind(x = lon * cos(lat0 * pi / 180) * 111.32, y = lat * 110.57)
}

# Distance (km) from each point to a polyline given by vertex vectors.
.dist_to_polyline <- function(plat, plon, vlat, vlon) {
  lat0 <- mean(vlat)
  p <- .km_xy(plat, plon, lat0)
  v <- .km_xy(vlat, vlon, lat0)
  best <- rep(Inf, nrow(p))
  for (k in seq_len(nrow(v) - 1)) {
    ax <- v[k, "x"]; ay <- v[k, "y"]
    dx <- v[k + 1, "x"] - ax; dy <- v[k + 1, "y"] - ay
    t  <- pmax(0, pmin(1, ((p[, "x"] - ax) * dx + (p[, "y"] - ay) * dy) / (dx^2 + dy^2)))
    d  <- sqrt((p[, "x"] - ax - t * dx)^2 + (p[, "y"] - ay - t * dy)^2)
    best <- pmin(best, d)
  }
  best
}

.bearing_deg <- function(lat1, lon1, lat2, lon2) {
  dx <- (lon2 - lon1) * cos((lat1 + lat2) / 2 * pi / 180)
  dy <- lat2 - lat1
  (atan2(dx, dy) * 180 / pi) %% 360
}

# Adds: line (nearest standard line to both endpoints), dmax_km (farther
# endpoint's distance to that line), angle_deg (0-90, heading vs. line).
on_line_geometry <- function(seg, stations) {
  lines <- as.numeric(names(which(table(stations$Line) >= 5)))

  d_start <- d_end <- matrix(NA_real_, nrow(seg), length(lines))
  line_bearing <- numeric(length(lines))
  for (j in seq_along(lines)) {
    s <- stations[stations$Line == lines[j], ]
    s <- s[order(s$Sta), ]
    d_start[, j] <- .dist_to_polyline(seg$StartLat, seg$StartLon, s$Lat, s$Lon)
    d_end[, j]   <- .dist_to_polyline(seg$EndLat,   seg$EndLon,   s$Lat, s$Lon)
    line_bearing[j] <- .bearing_deg(s$Lat[nrow(s)], s$Lon[nrow(s)], s$Lat[1], s$Lon[1])
  }

  d_both <- pmax(d_start, d_end)
  k      <- max.col(-d_both, ties.method = "first")
  seg_b  <- .bearing_deg(seg$StartLat, seg$StartLon, seg$EndLat, seg$EndLon)
  ang    <- abs(((seg_b - line_bearing[k]) + 180) %% 360 - 180)

  seg$line      <- lines[k]
  seg$dmax_km   <- d_both[cbind(seq_len(nrow(seg)), k)]
  seg$angle_deg <- pmin(ang, 180 - ang)
  seg
}

# effort_raw: the segments sheet (cruise names already recoded).
# Returns every segment with geometry columns plus:
#   long_enough, in_area, on_line, keep, reflagged (kept but TransectFlag OFF)
classify_effort_segments <- function(effort_raw, stations) {
  lon_min <- min(stations$Lon); lon_max <- max(stations$Lon)
  lat_min <- min(stations$Lat); lat_max <- max(stations$Lat)

  seg <- as.data.frame(effort_raw)
  seg$Date    <- as.Date(seg$StartDateTimeLocal)
  seg$mid_lat <- (seg$StartLat + seg$EndLat) / 2
  seg$mid_lon <- (seg$StartLon + seg$EndLon) / 2
  seg <- on_line_geometry(seg, stations)

  seg$long_enough <- !is.na(seg$SegmentLength_km) & seg$SegmentLength_km >= MIN_SEGMENT_KM
  seg$in_area     <- seg$mid_lon >= lon_min & seg$mid_lon <= lon_max &
                     seg$mid_lat >= lat_min & seg$mid_lat <= lat_max
  seg$on_line     <- seg$dmax_km < ON_LINE_DIST_KM & seg$angle_deg < ON_LINE_TOL_DEG
  seg$keep        <- seg$long_enough & seg$in_area & seg$on_line
  seg$reflagged   <- seg$keep & seg$TransectFlag != "ON"
  seg$north_of_main_grid <- north_of_main_grid(seg$mid_lat, seg$mid_lon, stations)
  seg
}

# TRUE where a point lies more than ON_LINE_DIST_KM beyond line 76.7 (the
# northernmost main line) on the side away from the other main lines, i.e. on
# the extra winter/spring northern lines. Signed cross-line distance measured
# perpendicular to line 76.7's overall bearing.
north_of_main_grid <- function(lat, lon, stations) {
  lines <- sort(as.numeric(names(which(table(stations$Line) >= 5))))
  ref <- stations[stations$Line == lines[1], ]; ref <- ref[order(ref$Sta), ]
  nxt <- stations[stations$Line == lines[2], ]
  lat0 <- mean(ref$Lat)
  a <- .km_xy(ref$Lat[1], ref$Lon[1], lat0); b <- .km_xy(ref$Lat[nrow(ref)], ref$Lon[nrow(ref)], lat0)
  u <- (b - a) / sqrt(sum((b - a)^2))
  cross <- function(la, lo) { p <- .km_xy(la, lo, lat0)
    (p[, "x"] - a[1, "x"]) * u[1, "y"] - (p[, "y"] - a[1, "y"]) * u[1, "x"] }
  grid_side <- sign(mean(cross(nxt$Lat, nxt$Lon)))  # side the next main line is on
  -grid_side * cross(lat, lon) > ON_LINE_DIST_KM
}

select_effort_segments <- function(effort_raw, stations, verbose = TRUE) {
  seg  <- classify_effort_segments(effort_raw, stations)
  kept <- seg[seg$keep, ]
  if (verbose) {
    on <- seg$TransectFlag == "ON"
    message("  Effort segment rule (>= ", MIN_SEGMENT_KM, " km, in study area, along a line: ",
            "both ends < ", ON_LINE_DIST_KM, " km from the same line, heading < ",
            ON_LINE_TOL_DEG, " deg):")
    message("    kept ", nrow(kept), " of ", nrow(seg), " segments, ",
            round(sum(kept$SegmentLength_km)), " km")
    message("    of which re-flagged OFF -> ON: ", sum(seg$reflagged), " segments, ",
            round(sum(seg$SegmentLength_km[seg$reflagged])), " km")
    message("    ON-flagged dropped: ", sum(on & !seg$keep), " segments, ",
            round(sum(seg$SegmentLength_km[on & !seg$keep], na.rm = TRUE)), " km (",
            sum(on & !seg$long_enough), " < ", MIN_SEGMENT_KM, " km, ",
            sum(on & seg$long_enough & !seg$in_area), " outside area, ",
            sum(on & seg$long_enough & seg$in_area & !seg$on_line), " not along a line)")
  }
  kept
}
