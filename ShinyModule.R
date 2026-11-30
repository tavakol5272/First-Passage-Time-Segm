library("shiny")
library("move2")
library("sf")
library("shinyBS")
library("segclust2d")

# to display messages to the user in the log file of the App in MoveApps
# one can use the function from the src/common/logger.R file:
# logger.fatal(), logger.error(), logger.warn(), logger.info(), logger.debug(), logger.trace()

## constants ##

# radii for the variance of log(FPT): 50 radii from 1 km to 1000 km, evenly spaced on a log scale
# (as 10^seq(3, 6, ...) in "firstPassageTime" / "Segmenting first passage time" of the book)
RADII <- 10^seq(3, 6, length.out = 50)

# minimum segment length: one week, as lmin = 168 hourly locations in the book
MIN_SEG_DAYS <- 7

# maximum number of segments per year of track, as Kmax = 12 for one year in the book
KMAX_PER_YEAR <- 12

# FPT plot: a gap between two locations is drawn in red if it is longer than GAP_FACTOR times the
# median sampling interval of the track and longer than GAP_MIN_DAYS (e.g. hourly data: gaps over 1 day)
GAP_FACTOR <- 10
GAP_MIN_DAYS <- 1

## helper functions ##

formatTime <- function(x) format(x, "%Y-%m-%d %H:%M:%S", tz = "UTC")

### Helper 1
# radius as text: metres below 1 km, otherwise km with one decimal
fmtRadius <- function(r) {
  ifelse(r < 1000, paste(round(r), "m"), paste(format(round(r / 1000, 1), nsmall = 1, trim = TRUE), "km"))
}

### Helper 2: metric projection for the FPT calculation
trackLtraj <- function(trk) {

  if (is.na(sf::st_crs(trk))) {
    return(list(problem = "no coordinate reference system"))
  }

  ok <- which(!sf::st_is_empty(trk))

  if (length(ok) < 3) {
    return(list(problem = "fewer than 3 locations"))
  }

  tms <- mt_time(trk)[ok]

  if (anyDuplicated(tms) > 0) {
    return(list(problem = "duplicated timestamps"))
  }

  ok <- ok[order(tms)]

  # trk is in longitude/latitude coordinates:
  # either already geographic or transformed to EPSG:4326 in data_ll
  ll <- sf::st_coordinates(trk[ok, ])

  # local metric projection centred on this track
  aeqd <- sprintf(
    "+proj=aeqd +lat_0=%.6f +lon_0=%.6f +units=m",
    mean(ll[, 2]),
    mean(ll[, 1])
  )

  # convert longitude/latitude to x/y in metres
  trk_m <- sf::st_transform(trk[ok, ], aeqd)
  xy <- sf::st_coordinates(trk_m)

  ltr <- adehabitatLT::as.ltraj(
    xy = data.frame(x = xy[, 1], y = xy[, 2]),
    date = as.POSIXct(mt_time(trk)[ok]),
    id = "track",
    typeII = TRUE,
    proj4string = sp::CRS(aeqd)
  )

  list(
    ltraj = ltr,
    rows = ok,
    problem = NA_character_
  )
}

### Helper 3
# variance of log(FPT) for each radius (column), as varlogfpt() of adehabitatLT
logVar <- function(m) {
  apply(m, 2, function(x) {
    x <- x[!is.na(x)]
    if (length(x) < 2) NA_real_ else var(log(x))
  })
}

### Helper 4
# candidate radii of a variance curve: the peak (highest variance) and the breaks in the trend
# of the curve, with the rule of "firstPassageTime": which(diff(floor(diff(vars))) == -1) + 1;
# a highest variance at the smallest or largest radius is not a real peak
findCandidates <- function(vars) {
  v <- as.numeric(vars)
  ok <- which(!is.na(v))
  if (length(ok) == 0) {
    return(list(table = data.frame(idx = integer(), name = character(), label = character()),
                peak = NA_integer_, atEdge = FALSE, noVar = TRUE))
  }
  peak <- which.max(v)
  atEdge <- peak %in% range(ok)
  brk <- which(diff(floor(diff(v))) == -1) + 1
  brk <- sort(setdiff(brk, if (!atEdge) peak))   # a break at the peak is shown once, as the peak
  idx <- c(if (!atEdge) peak, brk)
  name <- c(if (!atEdge) "Peak", if (length(brk) > 0) paste("Break", seq_along(brk)))
  tab <- if (length(idx) == 0) {
    data.frame(idx = integer(), name = character(), label = character())
  } else {
    data.frame(idx = idx, name = name, label = paste0(name, ": ", fmtRadius(RADII[idx])))
  }
  list(table = tab, peak = peak, atEdge = atEdge, noVar = FALSE)
}

### Helper 6
# TRUE if the current plot device is large enough for the margins set with par(mar);
# the browser can report a very small plot size for a moment, e.g. while the window
# is moved to another monitor, and plot() would then fail with "figure margins too large"
plotFits <- function(min_inch = 0.5) {
  mai <- par("mai")
  inner <- par("din") - c(mai[2] + mai[4], mai[1] + mai[3])
  all(inner > min_inch)
}

### Helper 7
# legend directly above the plot area, in rows of at most perRow entries;
# on a log axis par("usr") holds log10 values, hence 10^
topLegend <- function(legend, col, pch = NA, lty = NA, lwd = NA, xlog = FALSE, ylog = FALSE, perRow = 6) {
  usr <- par("usr")
  x <- mean(usr[1:2])
  y <- usr[4]
  if (xlog) x <- 10^x
  if (ylog) y <- 10^y
  legend(x = x, y = y, xjust = 0.5, yjust = 0, xpd = TRUE, ncol = min(length(legend), perRow),
         bty = "n", cex = 1.2, text.font = 2, legend = legend, col = col, pch = pch, lty = lty, lwd = lwd)
}

### Helper 8
# y axis labels of a log axis as plain numbers (0.05, 0.5, 5, 50) instead of 5e-02 ...
plainLogAxis <- function() {
  at <- axTicks(2)
  axis(2, at = at, labels = format(at, scientific = FALSE, drop0trailing = TRUE, trim = TRUE))
}

### Helper 9
# segment the log10 FPT series of one track into phases (Lavielle's penalised contrast, package
# segclust2d), as in "Segmenting first passage time" of Analysing and Mapping of Animal Movement in R:
# segments of at least one week (lmin from the median sampling interval of the track; 168 for
# hourly data as in the book), at most 12 segments per year, number of segments by the Lavielle criterion
segmentTrack <- function(fptv, tms) {
  keep <- which(!is.na(fptv) & fptv > 0)
  if (length(keep) < 2) return(list(problem = "no first passage times"))
  ord <- keep[order(tms[keep])]
  dt <- median(as.numeric(diff(tms[ord]), units = "secs"))
  if (!isTRUE(is.finite(dt) && dt > 0)) return(list(problem = "no sampling interval"))
  # segclust2d refuses lmin < 5: at least 5 locations are needed to estimate the variance of a segment
  lmin <- max(5, round(MIN_SEG_DAYS * 86400 / dt))
  years <- as.numeric(difftime(max(tms[ord]), min(tms[ord]), units = "days")) / 365.25
  Kmax <- min(KMAX_PER_YEAR * max(1, ceiling(years)), floor(length(ord) / lmin))
  if (Kmax < 2) return(list(problem = "shorter than two weeks of first passage times"))
  seg <- tryCatch(suppressMessages(suppressWarnings(
    segclust2d::segmentation(data.frame(logFpt = log10(fptv[ord])), seg.var = "logFpt",
                             lmin = lmin, Kmax = Kmax, subsample = FALSE, sameSigma = TRUE))),
    error = function(e) e)
  if (inherits(seg, "error")) return(list(problem = paste("segmentation failed:", conditionMessage(seg))))
  D <- segclust2d::chooseseg_lavielle(seg$likelihood$likelihood)$lavielle
  nseg <- seg$Kopt.lavielle
  # segment() prints "User-selected number of segment" also for the automatic choice: keep it out of the log
  path <- suppressMessages(segclust2d::segment(seg, nseg = nseg))
  list(rows = ord, begin = path$begin, end = path$end, nseg = nseg, lmin = lmin, Kmax = Kmax,
       criterion = data.frame(K = seq_along(D) + 1, D = D), problem = NA_character_)
}

### Helper 10
# colours of the tracks (FPT plot of all tracks) and of the segments (segment maps)
trackColours <- function(n) grDevices::hcl.colors(max(n, 2), "Dynamic")[seq_len(n)]
segColours <- function(n) grDevices::hcl.colors(max(n, 2), "Dark 3")[seq_len(n)]

### Helper 11
# Segment maps, as in "Segmenting first passage time" of the book: one map per segment on the land of
# Natural Earth, all maps with the same extent. Longitude/latitude (co) would be stretched east-west away
# from the equator with asp = 1, so the tracks and the land are projected to an azimuthal equidistant
# projection centred on the data (as for the FPT); the land is cut to the area of the data first, so that
# it can be projected without distortions.
# segMapBase(): projection, projected locations of the data shown and projected land
segMapBase <- function(ll, land) {
  aeqd <- sprintf("+proj=aeqd +lat_0=%.6f +lon_0=%.6f +units=m", mean(ll[, 2]), mean(ll[, 1]))
  toAeqd <- function(m) sf::sf_project(from = "EPSG:4326", to = aeqd, pts = m)
  landP <- NULL
  if (!is.null(land)) {
    pad <- pmax(2, 0.5 * c(diff(range(ll[, 1])), diff(range(ll[, 2]))))   # degrees around the data
    bb <- sf::st_bbox(c(xmin = max(-180, min(ll[, 1]) - pad[1]), ymin = max(-90, min(ll[, 2]) - pad[2]),
                        xmax = min(180, max(ll[, 1]) + pad[1]), ymax = min(90, max(ll[, 2]) + pad[2])),
                      crs = sf::st_crs(4326))
    s2 <- suppressMessages(sf::sf_use_s2(FALSE))   # cut on the plane, as the box is in degrees
    on.exit(suppressMessages(sf::sf_use_s2(s2)), add = TRUE)
    landP <- tryCatch(suppressMessages(suppressWarnings(
      sf::st_transform(sf::st_crop(sf::st_geometry(land), bb), aeqd))), error = function(e) NULL)
  }
  list(toAeqd = toAeqd, landP = landP)
}

# one empty map: sea light blue, land light green, extent of xyExtent
segMapPanel <- function(xyExtent, landP) {
  plot(xyExtent, type = "n", asp = 1, axes = FALSE, xlab = NA, ylab = NA)
  usr <- par("usr")
  rect(usr[1], usr[3], usr[2], usr[4], col = "#d4e8f5", border = NA)   # sea
  # land with thin, light borders, so that they are not mixed up with the tracks
  if (!is.null(landP)) plot(landP, col = "#eef3dc", border = "#d3d8c4", lwd = 0.3, add = TRUE)
  box(col = "black")
}

# one track: one map per segment; the whole track as a thin black line, the segment in its own colour, with a point at
# its start and end, so that a segment at one place is visible as well
drawSegMaps <- function(s, trackRows, co, tms, land) {
  mb <- segMapBase(co[trackRows, , drop = FALSE], land)
  xyAll <- mb$toAeqd(co[trackRows, , drop = FALSE])
  cols <- segColours(s$nseg)
  k <- s$nseg
  nc <- min(k, 3)
  par(mfrow = c(ceiling(k / nc), nc), mar = c(1, 0.5, 2.5, 0.5))
  for (i in seq_len(k)) {
    segMapPanel(xyAll, mb$landP)
    lines(xyAll, col = "black", lwd = 0.8)   # whole track: thin black line
    r <- s$rows[s$begin[i]:s$end[i]]
    xy <- mb$toAeqd(co[r, , drop = FALSE])
    lines(xy, col = cols[i], lwd = 2.5)
    points(xy[c(1, nrow(xy)), , drop = FALSE], pch = 21, bg = cols[i], col = "black", cex = 1.6)
    title(paste0("Segment ", i, " of ", k, ": ", format(min(tms[r]), "%d %b %Y", tz = "UTC"), " - ",
                 format(max(tms[r]), "%d %b %Y", tz = "UTC")), col.main = cols[i], cex.main = 1.3)
  }
}

# all tracks as one data set: one map per segment (a period of the whole data set), in the colour of the
# segment as for one track; the locations of the segment are drawn track by track (trackOf = track of
# every row), so that no line joins two animals; all tracks as thin black lines in the background (as the
# whole track for one track)
drawSegMapsAll <- function(s, trackOf, co, tms, land) {
  allRows <- s$rows
  mb <- segMapBase(co[allRows, , drop = FALSE], land)
  xyExtent <- mb$toAeqd(co[allRows, , drop = FALSE])
  # all tracks, each in time order, projected once
  xyTracks <- lapply(split(allRows, trackOf[allRows]), function(rr) mb$toAeqd(co[rr[order(tms[rr])], , drop = FALSE]))
  cols <- segColours(s$nseg)
  k <- s$nseg
  nc <- min(k, 3)
  par(mfrow = c(ceiling(k / nc), nc), mar = c(1, 0.5, 2.5, 0.5))
  for (i in seq_len(k)) {
    segMapPanel(xyExtent, mb$landP)
    for (xyT in xyTracks) lines(xyT, col = "black", lwd = 0.8)   # all tracks: thin black lines
    r <- s$rows[s$begin[i]:s$end[i]]
    for (rr in split(r, trackOf[r])) {
      rr <- rr[order(tms[rr])]
      xy <- mb$toAeqd(co[rr, , drop = FALSE])
      lines(xy, col = cols[i], lwd = 2.5)
      points(xy[c(1, nrow(xy)), , drop = FALSE], pch = 21, bg = cols[i], col = "black", cex = 1.6)
    }
    title(paste0("Segment ", i, " of ", k, ": ", format(min(tms[r]), "%d %b %Y", tz = "UTC"), " - ",
                 format(max(tms[r]), "%d %b %Y", tz = "UTC")), col.main = cols[i], cex.main = 1.3)
  }
}


####### shiny Interface
shinyModuleUserInterface <- function(id, label) {
  # all IDs of UI functions need to be wrapped in ns()
  ns <- NS(id)

  tagList(
    # tab names a bit bigger and tabs wider (default: 14px text, 15px padding left and right)
    # (the tabs above the plots are the only tabs of the App; !important overrides the Bootstrap defaults)
    tags$head(tags$style(".nav-tabs > li > a, .nav-tabs .nav-link { font-size: 17px !important; padding: 10px 28px !important; }")),
    titlePanel("First Passage Time Segmentation"),
    sidebarLayout(
      sidebarPanel(
        width = 3,
        h4("Choose radius"),
        # radius in use, candidate radii of the curve shown (one can be ticked), radius box if there is no peak
        uiOutput(ns("radius_ui")),
        actionButton(ns("use_radius"), "Use this radius", class = "btn-primary btn-block"),
        bsTooltip(id = ns("use_radius"), title = "Uses the ticked radius for the selection in the table (this track, or all tracks) and segments it again.", placement = "bottom", trigger = "hover", options = list(container = "body")),
        uiOutput(ns("radius_msg")),
        hr(),
        h4("Add columns to the return data"),
        # each column on its own; takes effect immediately
        checkboxInput(ns("add_fpt_value"), "fpt_value (first passage time, days)", value = FALSE),
        checkboxInput(ns("add_fpt_segment"), "fpt_segment (segment number)", value = FALSE),
        hr(),
        h4("Download"),
        downloadButton(ns("saveFptPlot"), "FPT plot (PNG)", class = "btn-sm"),
        downloadButton(ns("saveSegMaps"), "Segment maps (PNG)", class = "btn-sm"),
        downloadButton(ns("saveCsv"), "FPT values (CSV)", class = "btn-sm"),
        downloadButton(ns("saveSummary"), "Track summary (CSV)", class = "btn-sm"),
        downloadButton(ns("saveSegments"), "Segments (CSV)", class = "btn-sm")
      ),
      mainPanel(
        width = 9,
        h4("Tracks"),
        helpText("Click a track to show only that track. Click it again, or click 'All tracks', to show all tracks."),
        shinycssloaders::withSpinner(DT::dataTableOutput(ns("track_table"))),
        tabsetPanel(id = ns("main_tabs"), selected = "Choose radius",
          tabPanel("Choose radius", shinycssloaders::withSpinner(plotOutput(ns("vlf_plot"), height = "60vh"))),
          tabPanel("FPT plot", shinycssloaders::withSpinner(plotOutput(ns("fpt"), height = "60vh"))),
          tabPanel("Segments",
                   uiOutput(ns("seg_maps_title")),    # name of the track above the maps
                   shinycssloaders::withSpinner(imageOutput(ns("seg_maps"), height = "auto")),
                   uiOutput(ns("seg_criterion")),
                   uiOutput(ns("seg_table_title")),   # name of the track above the table
                   DT::dataTableOutput(ns("seg_table")))
        )
      )
    )
  )
}

# The parameter "data" is reserved for the data object passed on from the previous app
shinyModule <- function(input, output, session, data) {
  ns <- session$ns

  # the candidate radii and the radius box depend on the data and the selection: they are not saved and
  # restored with the other inputs (a restored old value would untick the radius in use at start)
  setBookmarkExclude(c("cand_radius", "radius_entered"))

  # longitude/latitude working copy;
  # keep the original workflow data and CRS unchanged
  data_ll <- if (
    is.na(sf::st_crs(data)) ||
    isTRUE(sf::st_is_longlat(data))
  ) {
    data
  } else {
    sf::st_transform(data, 4326)
  }

  # coordinates of all locations (NA for empty locations), for the segment maps
  co <- matrix(NA_real_, nrow = nrow(data_ll), ncol = 2)
  nonempty <- !sf::st_is_empty(data_ll)
  if (any(nonempty)) co[nonempty, ] <- sf::st_coordinates(data_ll[nonempty, ])[, 1:2]

  # land of Natural Earth for the segment maps, as in the book
  # (made valid once here, so that it can be cut to the area of each track in drawSegMaps)
  loadLand <- function() {
    s2 <- suppressMessages(sf::sf_use_s2(FALSE))
    on.exit(suppressMessages(sf::sf_use_s2(s2)))
    suppressWarnings(sf::st_make_valid(rnaturalearth::ne_countries(scale = "medium", returnclass = "sf")))
  }
  land <- tryCatch(loadLand(),
                   error = function(e) {
                     logger.warn(paste("The land for the segment maps could not be loaded:", conditionMessage(e)))
                     NULL
                   })

  base <- reactiveVal(NULL)          # FPT of all tracks for all RADII and the variance curves
  # radius of "All tracks" and of each track: a list with element 1 = all tracks (the data set as one unit)
  # and element j + 1 = track j; each list(value, idx, text), or NULL if there is no radius yet;
  # idx = position in RADII, NA for a radius entered by the user
  radii <- reactiveVal(NULL)
  radiusMsg <- reactiveVal(NULL)

  ## at App start: FPT of all tracks for all radii, variance curves, and the peaks as radius ##
  observeEvent(TRUE, {
    trackRows <- split(seq_len(nrow(data)), mt_track_id(data), drop = TRUE)
    tms <- mt_time(data)
    fptAll <- matrix(NA_real_, nrow = nrow(data), ncol = length(RADII))
    lts <- vector("list", length(trackRows))
    ltRows <- vector("list", length(trackRows))
    problems <- setNames(rep(NA_character_, length(trackRows)), names(trackRows))

    withProgress(message = paste("Calculating first passage times for", length(RADII), "radii to find the radius"),
                 detail = "this can take a moment ...", value = 0, {
      for (j in seq_along(trackRows)) {
        tid <- names(trackRows)[j]
        rows <- trackRows[[j]]
        lt <- trackLtraj(data_ll[rows, ])
        if (is.null(lt$ltraj)) {
          problems[tid] <- lt$problem
          logger.warn(paste0("First passage time could not be calculated for track ", tid, ": ", lt$problem, "."))
        } else {
          f <- adehabitatLT::fpt(lt$ltraj, radii = RADII, units = "days")
          fptAll[rows[lt$rows], ] <- as.matrix(f[[1]])
          lts[[j]] <- lt$ltraj
          ltRows[[j]] <- rows[lt$rows]
        }
        incProgress(1 / length(trackRows), detail = tid)
      }
    })

    # rows of each track with a location, in time order (for lines and maps)
    sortedRows <- lapply(trackRows, function(r) {
      r <- r[nonempty[r]]
      r[order(tms[r])]
    })

    b <- list(trackRows = trackRows, sortedRows = sortedRows, fptAll = fptAll, lts = lts, ltRows = ltRows,
              problems = problems, curveAll = logVar(fptAll),
              curves = lapply(trackRows, function(r) logVar(fptAll[r, , drop = FALSE])))
    base(b)

    # radius at start: "All tracks" uses the peak of the curve of all tracks; each track uses the peak of
    # its own curve, or, without a real peak, the peak of all tracks; without any real peak there is no
    # radius until the user chooses one
    peakOf <- function(vars) {
      cd <- findCandidates(vars)
      if (!is.na(cd$peak) && !cd$atEdge) cd$peak else NA_integer_
    }
    allPeak <- peakOf(b$curveAll)
    rAll <- if (is.na(allPeak)) NULL else list(value = RADII[allPeak], idx = allPeak,
                                               text = paste0(fmtRadius(RADII[allPeak]), " (Peak)"))
    rTracks <- lapply(seq_along(trackRows), function(j) {
      pk <- peakOf(b$curves[[j]])
      if (!is.na(pk)) {
        list(value = RADII[pk], idx = pk, text = paste0(fmtRadius(RADII[pk]), " (Peak)"))
      } else if (!is.na(allPeak)) {
        list(value = RADII[allPeak], idx = allPeak, text = paste0(fmtRadius(RADII[allPeak]), " (Peak of all tracks)"))
      } else {
        NULL
      }
    })
    radii(c(list(rAll), rTracks))
    logger.info(paste0("Radius at start: all tracks: ", if (is.null(rAll)) "none" else rAll$text, "; ",
                       paste0(names(trackRows), ": ",
                              vapply(rTracks, function(x) if (is.null(x)) "none" else x$text, character(1)),
                              collapse = "; "), "."))
  }, once = TRUE)

  ## track selection: 0 = all tracks, otherwise the number of the track ##
  selectedIdx <- reactiveVal(0)
  observe({
    b <- base()
    req(b)
    i <- input$track_table_rows_selected
    selectedIdx(if (length(i) == 1 && i >= 1 && i <= length(b$trackRows)) i else 0)
  })

  trackName <- function(i) {
    if (i == 0) "all tracks" else paste("track", names(base()$trackRows)[i])
  }

  ## radius of a selection: 0 = all tracks, otherwise track i ##
  radiusOf <- function(i) {
    rd <- radii()
    if (is.null(rd)) NULL else rd[[i + 1]]
  }
  radiusSel <- function(i) {   # value in m, NA if none
    ru <- radiusOf(i)
    if (is.null(ru)) NA_real_ else ru$value
  }
  radiusLabel <- function(i) {  # e.g. "5.4 km (Peak)", NULL if none
    ru <- radiusOf(i)
    if (is.null(ru)) NULL else ru$text
  }

  ## FPT and segmentation of track j at radius ru (cached by "track radius") ##
  fptCache <- new.env()   # FPT for a radius entered by the user
  segCache <- new.env()   # segmentations
  # FPT of the rows of track j (b$trackRows[[j]]) at radius ru
  fptOf <- function(j, ru) {
    b <- base()
    rows <- b$trackRows[[j]]
    if (!is.na(ru$idx)) return(b$fptAll[rows, ru$idx])   # one of the 50 radii: calculated at start
    v <- rep(NA_real_, length(rows))
    if (is.null(b$lts[[j]])) return(v)
    key <- paste(j, ru$value)
    if (is.null(fptCache[[key]])) {
      f <- adehabitatLT::fpt(b$lts[[j]], radii = ru$value, units = "days")
      assign(key, f[[1]][, 1], envir = fptCache)
    }
    v[match(b$ltRows[[j]], rows)] <- fptCache[[key]]
    v
  }
  # segmentations of the tracks js, each at its radius in rus (a list); a track is segmented only
  # once per radius; returns one segmentation per track (rows = row numbers of the data, med = median
  # FPT of each segment)
  segsOf <- function(js, rus) {
    b <- base()
    tms <- mt_time(data)
    tids <- names(b$trackRows)
    keys <- vapply(seq_along(js), function(k) if (is.null(rus[[k]])) "" else paste(js[k], rus[[k]]$value), "")
    todo <- which(keys != "" & !vapply(keys, function(x) x != "" && !is.null(segCache[[x]]), logical(1)))
    if (length(todo) > 0) {
      withProgress(message = "Segmenting first passage times", value = 0, {
        for (k in todo) {
          j <- js[k]
          rows <- b$trackRows[[j]]
          fv <- fptOf(j, rus[[k]])
          s <- segmentTrack(fv, tms[rows])
          if (is.na(s$problem)) {
            s$med <- vapply(seq_len(s$nseg), function(i) 10^median(log10(fv[s$rows[s$begin[i]:s$end[i]]])), numeric(1))
            s$rows <- rows[s$rows]   # back to row numbers of the data
          } else {
            logger.warn(paste0("Track ", tids[j], " was not segmented at radius ", fmtRadius(rus[[k]]$value), ": ",
                               s$problem, "."))
          }
          assign(keys[k], s, envir = segCache)
          incProgress(1 / length(todo), detail = tids[j])
        }
      })
    }
    lapply(seq_along(js), function(k) if (keys[k] == "") list(problem = "no radius chosen") else segCache[[keys[k]]])
  }

  ## the two analyses ##
  # "All tracks": the data set as one unit. The FPT of every location is calculated at the radius of all
  # tracks (each animal leaves its own circle); the FPT values of all tracks are then put together into
  # one series sorted by time, which is segmented as one series: the segments are periods of the whole
  # data set. Used for the views of "All tracks", the output data and the CSV downloads.
  allSegCache <- new.env()   # segmentation of all tracks, by radius
  allRes <- reactive({
    b <- base()
    req(b)
    ru <- radiusOf(0)
    if (is.null(ru)) return(NULL)
    fptv <- rep(NA_real_, nrow(data))
    for (j in seq_along(b$trackRows)) fptv[b$trackRows[[j]]] <- fptOf(j, ru)
    key <- as.character(ru$value)
    s <- allSegCache[[key]]
    if (is.null(s)) {
      withProgress(message = "Segmenting first passage times of all tracks", value = 0.5, {
        s <- segmentTrack(fptv, mt_time(data))   # sorted by time; rows are row numbers of the data
      })
      if (is.na(s$problem)) {
        s$med <- vapply(seq_len(s$nseg), function(i) 10^median(log10(fptv[s$rows[s$begin[i]:s$end[i]]])), numeric(1))
        logger.info(paste0("All tracks segmented at radius ", fmtRadius(ru$value), ": ", s$nseg, " segments."))
      } else {
        logger.warn(paste0("All tracks were not segmented at radius ", fmtRadius(ru$value), ": ", s$problem, "."))
      }
      assign(key, s, envir = allSegCache)
    }
    list(fptv = fptv, radius = ru$value, seg = s)
  })
  # each track at its own radius; used for the views of one track and the track table
  ownSegs <- reactive({
    b <- base()
    req(b)
    js <- seq_along(b$trackRows)
    segsOf(js, lapply(js, radiusOf))
  })

  # segment number of every location (analysis "All tracks"); NA where the location has no FPT
  # or the data set could not be segmented
  segColumn <- reactive({
    ar <- allRes()
    col <- rep(NA_integer_, nrow(data))
    if (!is.null(ar) && is.na(ar$seg$problem)) col[ar$seg$rows] <- findInterval(seq_along(ar$seg$rows), ar$seg$begin)
    col
  })

  # table of the segments of one segmentation (one track, or all tracks as one data set), one row per
  # segment as the tables of the book; one row with a note if it could not be segmented
  segTable <- function(s, ru) {
    tms <- mt_time(data)
    rad <- if (is.null(ru)) NA else fmtRadius(ru$value)
    if (!is.na(s$problem)) {
      return(data.frame("Radius" = rad, "Segment" = NA, "From (UTC)" = NA, "To (UTC)" = NA,
                        "Median first passage time (days)" = NA, "Note" = paste("not segmented:", s$problem),
                        check.names = FALSE))
    }
    do.call(rbind, lapply(seq_len(s$nseg), function(i) {
      r <- s$rows[s$begin[i]:s$end[i]]
      data.frame("Radius" = rad, "Segment" = i,
                 "From (UTC)" = formatTime(min(tms[r])), "To (UTC)" = formatTime(max(tms[r])),
                 "Median first passage time (days)" = round(s$med[i], 1),
                 "Note" = "", check.names = FALSE)
    }))
  }

  ## track table, with "All tracks" as the last row: each row with its own radius and segments ##
  overview <- reactive({
    b <- base()
    req(b)
    os <- ownSegs()
    ar <- allRes()
    tms <- mt_time(data)
    tids <- names(b$trackRows)
    ov <- do.call(rbind, lapply(seq_along(tids), function(j) {
      rows <- b$trackRows[[j]]
      s <- os[[j]]
      note <- if (!is.na(b$problems[j])) paste("not calculated:", b$problems[j])
              else if (!is.na(s$problem)) paste("not segmented:", s$problem) else ""
      data.frame("Track" = tids[j],
                 "First timestamp (UTC)" = formatTime(min(tms[rows])),
                 "Last timestamp (UTC)" = formatTime(max(tms[rows])),
                 "Locations" = length(rows),
                 "Radius" = if (is.null(radiusLabel(j))) "none yet" else radiusLabel(j),
                 "Segments" = if (is.na(s$problem)) s$nseg else NA,
                 "Note" = note,
                 check.names = FALSE)
    }))
    sAll <- if (is.null(ar)) NULL else ar$seg
    rbind(ov, data.frame("Track" = "All tracks",
                         "First timestamp (UTC)" = formatTime(min(tms)),
                         "Last timestamp (UTC)" = formatTime(max(tms)),
                         "Locations" = nrow(data),
                         "Radius" = if (is.null(radiusLabel(0))) "none yet" else radiusLabel(0),
                         "Segments" = if (!is.null(sAll) && is.na(sAll$problem)) sAll$nseg else NA,
                         "Note" = if (!is.null(sAll) && !is.na(sAll$problem)) paste("not segmented:", sAll$problem) else "",
                         check.names = FALSE))
  })

  output$track_table <- DT::renderDataTable({
    ov <- overview()
    # keep the selection if it is still valid; otherwise (e.g. at start) the row "All tracks" is selected
    sel <- isolate(input$track_table_rows_selected)
    if (!(length(sel) == 1 && sel >= 1 && sel <= nrow(ov))) sel <- nrow(ov)
    dt <- DT::datatable(ov, rownames = FALSE,
                        selection = list(mode = "single", selected = sel, target = "row"),
                        options = list(dom = "t", paging = FALSE, ordering = FALSE, scrollY = 200, scrollCollapse = TRUE))
    DT::formatStyle(dt, "Track", target = "row", fontWeight = DT::styleEqual("All tracks", "bold"))
  })
  ## Choose radius: variance curve and candidates of the selection ##
  curveSel <- reactive({
    b <- base()
    req(b)
    i <- selectedIdx()
    vars <- if (i == 0) b$curveAll else b$curves[[i]]
    c(findCandidates(vars), list(vars = vars, scope = trackName(i)))
  })

  # the candidate that is the radius in use of the selection (ticked and marked "(in use)");
  # empty if the radius in use is not one of the candidates shown
  inUseTick <- reactive({
    cv <- curveSel()
    r <- radiusSel(selectedIdx())
    if (is.na(r)) return(character())
    as.character(cv$table$idx[RADII[cv$table$idx] == r])
  })

  output$radius_ui <- renderUI({
    cv <- curveSel()
    i <- selectedIdx()
    lab <- radiusLabel(i)
    tab <- cv$table
    tick <- inUseTick()
    # a line above the candidates only if the radius in use is not one of them
    info <- if (is.null(lab)) {
      p("No radius yet. Choose one below.", style = "color: #d9822b;")
    } else if (length(tick) == 0) {
      p(paste("In use:", lab), style = "color: #777777;")
    }
    noPeak <- cv$noVar || cv$atEdge
    tagList(
      info,
      if (nrow(tab) > 0) {
        # the candidate in use is ticked and marked; ticking another one and clicking "Use this radius" changes it
        checkboxGroupInput(ns("cand_radius"), label = paste0("Candidate radii (", cv$scope, ")"),
                           choiceNames = ifelse(as.character(tab$idx) %in% tick, paste(tab$label, "(in use)"), tab$label),
                           choiceValues = as.character(tab$idx),
                           selected = tick)
      },
      if (noPeak) {
        tagList(
          p(if (cv$noVar) paste0("No variance of log(FPT) could be calculated for ", cv$scope, ". Enter a radius:")
            else if (nrow(tab) > 0) "No clear peak. Choose a candidate or enter a radius:"
            else "No clear peak. Enter a radius:",
            style = "color: #d9822b;"),
          numericInput(ns("radius_entered"), "Radius (m)", value = NA, min = 1)
        )
      }
    )
  })

  # only one candidate can be ticked: a new tick removes the previous one
  prevTick <- reactiveVal(character())
  # the checkboxes are drawn again (with the radius in use ticked) when the selection or the radius changes
  observeEvent(list(curveSel(), radii()), prevTick(inUseTick()))
  observeEvent(input$cand_radius, {
    new <- input$cand_radius
    if (length(new) > 1) {
      keep <- setdiff(new, prevTick())
      if (length(keep) != 1) keep <- new[length(new)]
      updateCheckboxGroupInput(session, "cand_radius", selected = keep)
      prevTick(keep)
    } else {
      prevTick(new)
    }
  }, ignoreNULL = FALSE)

  # "Use this radius": changes the radius of the selection only: of one track, or of "All tracks"
  # (the data set as one unit; the radius of every track in the analysis of all tracks)
  observeEvent(input$use_radius, {
    cv <- curveSel()
    i <- selectedIdx()
    tick <- input$cand_radius
    tick <- tick[tick %in% as.character(cv$table$idx)]
    if (length(tick) == 1) {
      j <- as.integer(tick)
      name <- cv$table$name[cv$table$idx == j]
      ru <- list(value = RADII[j], idx = j, text = paste0(fmtRadius(RADII[j]), " (", name, ")"))
    } else if ((cv$noVar || cv$atEdge) && isTRUE(is.finite(input$radius_entered) && input$radius_entered > 0)) {
      r <- input$radius_entered
      ru <- list(value = r, idx = NA_integer_, text = paste0(fmtRadius(r), " (entered)"))
    } else {
      msg <- if (cv$noVar || cv$atEdge) "Please tick a candidate radius or enter a radius larger than 0 m."
             else "Please tick a candidate radius."
      radiusMsg(msg)
      logger.info(msg)
      return()
    }
    rd <- radii()
    rd[i + 1] <- list(ru)
    radii(rd)
    radiusMsg(NULL)
    logger.info(paste0("Radius of ", cv$scope, ": ", ru$text, "."))
    # show the result: open the tab "FPT plot"
    updateTabsetPanel(session, "main_tabs", selected = "FPT plot")
  })

  output$radius_msg <- renderUI({
    if (!is.null(radiusMsg())) p(radiusMsg(), style = "color: red;")
  })

  output$vlf_plot <- renderPlot({
    cv <- curveSel()
    validate(need(!cv$noVar, paste0("No variance of log(FPT) could be calculated for ", cv$scope, ".")))
    rSel <- radiusSel(selectedIdx())   # radius in use of the selection
    tab <- cv$table
    par(mar = c(5.1, 4.1, 6, 2.1))   # extra space at the top for the legend
    validate(need(plotFits(), "The plot area is too small. Please enlarge the window."))
    plot(RADII, cv$vars, type = "b", pch = 20, log = "x", main = "", xaxt = "n",
         xlab = "radius (log scale)", ylab = "variance of log(FPT)")
    at <- 10^(3:6)
    axis(1, at = at, labels = fmtRadius(at))
    title(main = paste0(toupper(substr(cv$scope, 1, 1)), substring(cv$scope, 2)), line = 3.5)   # title above the legend
    usr <- par("usr")
    # the radius in use first, so that the lines and names of the candidates are drawn on top of it
    if (!is.na(rSel)) abline(v = rSel, col = "blue", lty = 2, lwd = 2)
    if (nrow(tab) > 0) {
      isPeak <- tab$name == "Peak"
      cols <- ifelse(isPeak, "red", "grey30")
      abline(v = RADII[tab$idx], col = cols, lwd = ifelse(isPeak, 2, 1))
      if (any(isPeak)) points(RADII[tab$idx[isPeak]], cv$vars[tab$idx[isPeak]], pch = 19, cex = 2, col = "red")
      # name and value of each candidate, from the top down, to the right of its line (with some space,
      # so that the name is not on the line or the point of the peak)
      text(x = RADII[tab$idx], y = usr[4] - 0.02 * diff(usr[3:4]), labels = tab$label,
           srt = 90, adj = c(1, 1.8), col = cols, font = 2, cex = 1.1)
    }
    topLegend(legend = c("peak", "break", "radius in use"), col = c("red", "grey30", "blue"),
              lty = c(1, 1, 2), lwd = c(2, 1, 2), xlog = TRUE)
  }, execOnResize = TRUE)   # redraw on resize (e.g. moving to another monitor) instead of replaying

  ## FPT plot: FPT over time at the radius in use, as the figure "First passage time for each
  ## position at different scales" of "firstPassageTime" (grey points, black line, "Radius ... metres") ##
  # data of the plot; used by the tab "FPT plot" and the download "FPT plot (PNG)"
  fptPlotData <- reactive({
    b <- base()
    req(b)
    i <- selectedIdx()
    ru <- radiusOf(i)
    validate(need(!is.null(ru), paste0("Choose a radius for ", trackName(i), " first in the sidebar ('Choose radius').")))
    tids <- names(b$trackRows)
    tms <- mt_time(data)
    idxs <- if (i == 0) seq_along(tids) else i
    # FPT of the tracks shown at the radius of the selection
    fptv <- rep(NA_real_, nrow(data))
    for (j in idxs) fptv[b$trackRows[[j]]] <- fptOf(j, ru)
    # rows of each track in time order: all tracks are drawn track by track, each in its own colour, at the
    # radius of all tracks; locations without FPT stay in, so the line has gaps there (as in the book)
    rl <- lapply(idxs, function(j) {
      r <- b$trackRows[[j]]
      r[order(tms[r])]
    })
    has <- vapply(rl, function(r) any(!is.na(fptv[r])), logical(1))
    validate(need(any(has), paste0("No first passage times could be calculated for ", trackName(i), ".")))
    title <- paste0("Radius ", format(round(ru$value), big.mark = ",", scientific = FALSE), " metres (", trackName(i), ")")
    # long gaps in the data: more than GAP_FACTOR times the median interval of the track and more than
    # GAP_MIN_DAYS; the line across them is drawn in red, so that it does not look like real values
    gaps <- lapply(rl, function(r) {
      dt <- diff(as.numeric(tms[r]))
      if (length(dt) == 0) return(integer())
      thr <- max(GAP_FACTOR * median(dt[dt > 0]), GAP_MIN_DAYS * 86400)
      which(dt > thr)   # gap between location g and g + 1
    })
    list(f = list(fptv = fptv), tms = tms, rl = rl, has = has, gaps = gaps, labels = tids[idxs], title = title,
         # one colour per track, the same for one track and for all tracks
         cols = trackColours(length(tids))[idxs], scope = trackName(i))
  })

  # legend entries of the FPT plot: the tracks (if several) and the data gaps (if any)
  fptLegend <- function(d) {
    multi <- sum(d$has) > 1
    anyGap <- any(vapply(seq_along(d$rl), function(k) {
      g <- d$gaps[[k]]
      v <- d$f$fptv[d$rl[[k]]]
      d$has[k] && any(!is.na(v[g]) & !is.na(v[g + 1]))
    }, logical(1)))
    list(legend = c(if (multi) d$labels[d$has], if (anyGap) "long gap in the data"),
         col = c(if (multi) d$cols[d$has], if (anyGap) "red"),
         lwd = c(if (multi) rep(2, sum(d$has)), if (anyGap) 2))
  }

  # margins of the FPT plot, with space at the top for the legend; returns the number of legend rows
  fptPlotMar <- function(d) {
    n <- length(fptLegend(d)$legend)
    nr <- if (n > 0) ceiling(n / 6) else 0
    par(mar = c(5.1, 4.1, 3.5 + 1.6 * nr, 2.1))
    nr
  }

  drawFptPlot <- function(d, nr) {
    allr <- unlist(d$rl[d$has])
    plot(d$tms[allr], d$f$fptv[allr], type = "n", main = "", xlab = "Time", ylab = "FPT (days)", bty = "n")
    title(main = d$title, line = 1.6 * nr + 1.2)
    for (k in which(d$has)) {
      r <- d$rl[[k]]
      t <- d$tms[r]
      v <- d$f$fptv[r]
      g <- d$gaps[[k]]
      points(t, v, pch = 16, col = adjustcolor("grey", 0.1))
      # the line of the track, interrupted at the long gaps (an NA after location g breaks the line) ...
      brk <- rep(seq_along(v), times = ifelse(seq_along(v) %in% g, 2, 1))
      y <- v[brk]
      y[duplicated(brk)] <- NA
      lines(t[brk], y, col = d$cols[k])
      # ... and the long gaps in red
      if (length(g) > 0) segments(t[g], v[g], t[g + 1], v[g + 1], col = "red", lwd = 2)
    }
    leg <- fptLegend(d)
    if (length(leg$legend) > 0) topLegend(legend = leg$legend, col = leg$col, lty = 1, lwd = leg$lwd)
  }

  output$fpt <- renderPlot({
    d <- fptPlotData()
    nr <- fptPlotMar(d)
    validate(need(plotFits(), "The plot area is too small. Please enlarge the window."))
    drawFptPlot(d, nr)
  }, execOnResize = TRUE)   # redraw on resize (e.g. moving to another monitor) instead of replaying

  ## Segments: maps, Lavielle criterion and table ##
  # the segmentation shown: one track at its own radius (i > 0), or all tracks as one data set at the
  # radius of all tracks (i = 0); list(s, ru) or NULL if there is no radius
  segView <- reactive({
    b <- base()
    req(b)
    i <- selectedIdx()
    if (i == 0) {
      ar <- allRes()
      if (is.null(ar)) NULL else list(s = ar$seg, ru = radiusOf(0))
    } else {
      if (is.null(radiusOf(i))) NULL else list(s = ownSegs()[[i]], ru = radiusOf(i))
    }
  })

  # segment maps of the selection as a PNG file: 1200 px wide, 400 px per row of maps (used for the tab
  # "Segments" and for the download "Segment maps (PNG)"); NULL if there are no segments to draw
  writeSegMaps <- function(file, sv, i) {
    b <- base()
    s <- sv$s
    if (!is.na(s$problem)) return(NULL)
    png(file, width = 1200, height = 400 * ceiling(s$nseg / min(s$nseg, 3)))
    on.exit(dev.off())
    if (i > 0) {
      drawSegMaps(s, b$sortedRows[[i]], co, mt_time(data), land)
    } else {
      # all tracks as one data set: track of every row, so that a segment is drawn track by track
      trackOf <- rep(NA_integer_, nrow(data))
      for (j in seq_along(b$trackRows)) trackOf[b$trackRows[[j]]] <- j
      drawSegMapsAll(s, trackOf, co, mt_time(data), land)
    }
    file
  }

  # the segment maps are drawn once into a PNG of fixed size and shown scaled to the width of the tab,
  # so they do not depend on the window size: a download, resizing the window or moving it to another
  # monitor does not redraw them; the PNG of each selection and radius is kept (segMapFiles), so the maps
  # are shown at once when the selection is chosen again; the files are deleted when the session ends
  segMapFiles <- new.env()
  session$onSessionEnded(function() unlink(unlist(mget(ls(segMapFiles), envir = segMapFiles))))

  output$seg_maps <- renderImage({
    i <- selectedIdx()
    sv <- segView()
    validate(need(!is.null(sv), paste0("Choose a radius for ", trackName(i), " first in the sidebar ('Choose radius').")))
    validate(need(is.na(sv$s$problem), paste0(if (i == 0) "All tracks were" else paste("Track", names(base()$trackRows)[i], "was"),
                                              " not segmented: ", sv$s$problem, ".")))
    key <- paste(i, radiusSel(i))
    file <- segMapFiles[[key]]
    if (is.null(file) || !file.exists(file)) {
      file <- writeSegMaps(tempfile(fileext = ".png"), sv, i)
      assign(key, file, envir = segMapFiles)
    }
    list(src = file, contentType = "image/png", width = "100%", alt = "Segment maps")
  }, deleteFile = FALSE)

  # name of the selection and radius above the maps and above the table
  segRadiusText <- function(i) {
    r <- radiusSel(i)
    if (is.na(r)) "" else paste0(", radius ", fmtRadius(r))
  }

  output$seg_maps_title <- renderUI({
    b <- base()
    req(b)
    i <- selectedIdx()
    h4(paste0(if (i == 0) "All tracks" else paste("Track", names(b$trackRows)[i]), segRadiusText(i)),
       style = "font-weight: bold;")
  })

  output$seg_table_title <- renderUI({
    b <- base()
    req(b, segView())
    i <- selectedIdx()
    h4(paste0(if (i == 0) "Segments of all tracks" else paste("Segments of track", names(b$trackRows)[i]),
              segRadiusText(i)),
       style = "font-weight: bold; margin-top: 1.5em;")
  })

  output$seg_criterion <- renderUI({
    sv <- segView()
    req(sv)
    s <- sv$s
    req(is.na(s$problem))
    d <- s$criterion
    Dtxt <- lapply(seq_len(nrow(d)), function(k) {
      txt <- paste0(d$K[k], ": ", round(d$D[k], 2))
      if (d$K[k] == s$nseg) strong(txt) else txt
    })
    p(paste0("Number of segments: ", s$nseg, ", chosen by the Lavielle criterion ",
             "(minimum segment length one week = ", s$lmin, " locations; at most ", s$Kmax, " segments). ",
             "D by number of segments (a value above 0.75 supports that number): "),
      do.call(tagList, Map(function(x, k) if (k < length(Dtxt)) tagList(x, " | ") else x, Dtxt, seq_along(Dtxt))))
  })

  output$seg_table <- DT::renderDataTable({
    sv <- segView()
    req(sv)
    DT::datatable(segTable(sv$s, sv$ru), rownames = FALSE, selection = "none",
                  options = list(dom = "t", paging = FALSE, ordering = FALSE))
  })

  ## downloads ##
  # part of the file name: the track name (i > 0) or "all_tracks" (i = 0), and the radius in use of the
  # selection (e.g. "X742_1.5km"), so that files of different selections and radii are not mixed up;
  # characters not allowed in file names are replaced by "_"
  fileTag <- function(i, withRadius = TRUE) {
    tag <- if (i == 0) "all_tracks" else gsub("[^A-Za-z0-9._-]", "_", names(base()$trackRows)[i])
    r <- radiusSel(i)
    if (withRadius && !is.na(r)) tag <- paste0(tag, "_", gsub(" ", "", fmtRadius(r)))
    tag
  }
  # the FPT plot as shown in the tab "FPT plot" (selected track or all tracks, radius in use)
  output$saveFptPlot <- downloadHandler(
    filename = function() paste0("FPT_plot_", fileTag(selectedIdx()), ".png"),
    content = function(file) {
      d <- tryCatch(fptPlotData(), error = function(e) conditionMessage(e))
      png(file, width = 1200, height = 700)
      on.exit(dev.off())
      if (is.character(d)) {
        plot.new()
        text(0.5, 0.5, d, cex = 1.5)   # e.g. "Choose a radius first ..."
      } else {
        nr <- fptPlotMar(d)   # margins first, before the plot is drawn
        drawFptPlot(d, nr)
      }
    }
  )

  # the segment maps as shown in the tab "Segments"
  output$saveSegMaps <- downloadHandler(
    filename = function() paste0("FPT_segment_maps_", fileTag(selectedIdx()), ".png"),
    content = function(file) {
      sv <- segView()
      if (is.null(sv) || is.null(writeSegMaps(file, sv, selectedIdx()))) {
        png(file, width = 1200, height = 300)
        on.exit(dev.off())
        plot.new()
        text(0.5, 0.5, "There are no segments to save.", cex = 1.5)
      }
    }
  )

  # the CSV downloads and the output data refer to "All tracks": every track at the radius of all tracks
  output$saveCsv <- downloadHandler(
    filename = function() paste0("FPT_values_", fileTag(0), ".csv"),
    content = function(file) {
      shinybusy::show_modal_spinner(text = "Preparing table ...")
      on.exit(shinybusy::remove_modal_spinner())
      ar <- allRes()
      if (is.null(ar)) {
        write.csv(data.frame(Note = "No radius for all tracks: choose one in the sidebar first ('All tracks' selected)."),
                  file, row.names = FALSE)
        return(invisible())
      }
      d <- data
      out <- data.frame(as.character(mt_track_id(d)),
                        formatTime(mt_time(d)),
                        "location_long" = co[, 1],
                        "location_lat" = co[, 2],
                        "fpt_value" = ar$fptv,
                        "fpt_unit" = "days",
                        "radius_m" = round(ar$radius),   # whole metres
                        "fpt_segment" = segColumn(),
                        check.names = FALSE)
      names(out)[1:2] <- c(mt_track_id_column(d), paste0(mt_time_column(d), "_UTC"))
      write.csv(out, file, row.names = FALSE)
    }
  )

  # the track table: each track with its own radius and segments, "All tracks" with the radius of all tracks
  output$saveSummary <- downloadHandler(
    filename = function() paste0("FPT_track_summary_", fileTag(0, withRadius = FALSE), ".csv"),
    content = function(file) {
      out <- overview()
      n <- length(base()$trackRows)
      out$radius_m <- round(c(vapply(seq_len(n), radiusSel, numeric(1)), radiusSel(0)))   # whole metres
      write.csv(out, file, row.names = FALSE)
    }
  )

  output$saveSegments <- downloadHandler(
    filename = function() paste0("FPT_segments_", fileTag(0), ".csv"),
    content = function(file) {
      ar <- allRes()
      if (is.null(ar)) {
        write.csv(data.frame(Note = "No radius for all tracks: choose one in the sidebar first ('All tracks' selected)."),
                  file, row.names = FALSE)
        return(invisible())
      }
      out <- segTable(ar$seg, radiusOf(0))   # segments of all tracks as one data set
      out$radius_m <- round(ar$radius)   # whole metres
      out$min_segment_days <- MIN_SEG_DAYS
      write.csv(out, file, row.names = FALSE)
    }
  )

  # columns of the input data that are replaced; each is reported once in the log
  overwriteWarned <- character()

  # data must be returned. Either the unmodified input data, or the modified data by the app;
  # the columns refer to "All tracks": every track at the radius of all tracks
  reactive({
    ar <- allRes()

    if (is.null(ar)) {
      return(data)
    }

    # one checkbox per column ("Add columns to the return data"); they take effect immediately
    out <- data
    if (isTRUE(input$add_fpt_value)) out$fpt_value <- ar$fptv
    if (isTRUE(input$add_fpt_segment)) out$fpt_segment <- segColumn()

    replaced <- setdiff(intersect(c("fpt_value", "fpt_segment"), names(out)), overwriteWarned)
    replaced <- replaced[replaced %in% names(data)]
    if (length(replaced) > 0) {
      logger.warn(paste0("The input data already contains the column(s) ", paste(replaced, collapse = ", "),
                         ". They are replaced by the values of this App."))
      overwriteWarned <<- c(overwriteWarned, replaced)
    }
    out
  })
}
