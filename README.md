# First Passage Time Segmentation

MoveApps

Github repository: https://github.com/movestore/First-Passage-Time-Segm

## Description
Calculates the first passage time (FPT) of every location for a range of radii, helps to choose the radius from the variance of log(FPT), and divides the FPT series into behavioural phases (e.g. breeding, wintering, migration) with a penalised contrast segmentation. Results are shown for each track and for all tracks together in a variance plot, an FPT plot over time, one map per segment and a table of the segments.

## Documentation
The methods of this App are taken from the book *Analysing and Mapping of Animal Movement in R* by Bart Kranstauber, Kamran Safi and Anne K. Scharf (sections 4.1.2 and 5.3.3).

### First passage time
The first passage time of a location is the time (in days) an animal needs to leave a circle of a given radius around that location. Short FPTs indicate fast, directed movement (e.g. migration), long FPTs that the animal stays in an area (e.g. breeding, wintering). At the start and end of a track the FPT is NA, because the data begin or end before the animal leaves the circle.

### Choosing the radius
At start, the FPT is calculated for 50 radii from 1 km to 1000 km (log scale). The tab **Choose radius** shows the variance of log(FPT) for each radius. Its peak marks the scale at which the animal concentrates its movement (area-restricted search); other changes of trend in the curve mark further scales. The candidate radii are:

- **Peak**: the highest variance (not shown if it lies at the smallest or largest radius).
- **Break 1, 2, ...**: changes of trend in the curve.

The candidates are labelled on the plot; the radius in use is the blue dashed line.

### Each track and all tracks
Each track and **All tracks** (the whole data set as one unit, last row of the table) have their own radius; at start it is the peak of their own curve. `Use this radius` changes only the radius of the selected row.

### FPT plot
The FPT over time at the radius in use, one colour per track; long gaps in the data are drawn in red.

### Segmentation
The FPT series (log10) at the radius in use is divided into segments of constant typical FPT with the R package `segclust2d`. Segments last at least one week; the number of segments is chosen automatically by the Lavielle criterion (D above 0.75). "All tracks" is segmented as one series, so its segments are periods of the whole data set.

The tab **Segments** shows one map per segment, the D values and a table with start, end and median FPT of each segment (high median FPT: the animal stays; low: it moves). The segments depend on the radius, so it helps to compare two or three candidate radii.

### Reference
Kranstauber, B., Safi, K. & Scharf, A. K. Analysing and Mapping of Animal Movement in R.

### Application scope
#### Generality of App usability
Developed with GPS data of migratory birds, but usable for any species that moves on scales between 1 km and 1000 km.

#### Required data properties
Each track needs at least 3 locations with unique timestamps. Regularly sampled data work best; one location per hour is a good resolution (it can be set when the data are selected from Movebank). Very dense data make the App slow.

### Input type
`move2::move2_loc`

### Output type
`move2::move2_loc`

### Artefacts
The following files can be downloaded optionally (to disk).

`FPT_plot_<selection>_<radius>.png`: The FPT plot of the selected track or of all tracks, as shown in the tab "FPT plot".

`FPT_segment_maps_<selection>_<radius>.png`: The segment maps of the selected track or of all tracks, as shown in the tab "Segments".

`FPT_values_all_tracks_<radius>.csv`: Track, time, longitude, latitude, FPT (days), radius (m) and segment number of every location, for the analysis of all tracks (radius of all tracks, segments of all tracks as one data set).

`FPT_track_summary_all_tracks.csv`: The track table: first and last timestamp, number of locations, radius, number of segments and notes of each track and of all tracks, with the radius in metres.

`FPT_segments_all_tracks_<radius>.csv`: The segments of all tracks as one data set: start, end, median FPT, radius and minimum segment length.

### Settings
The App has no settings in the MoveApps workflow; everything is chosen in the App.

`Track table`: click a track, or "All tracks" (selected at start).

`Candidate radii`: the peak and breaks of the selection; the radius in use is ticked and marked "(in use)". Only one can be ticked.

`Radius (m)`: shown only if there is no real peak; a radius can be entered.

`Use this radius`: uses the ticked (or entered) radius for the selected row.

`fpt_value` / `fpt_segment` (add_fpt_value / add_fpt_segment): add these columns to the output data. Default: not selected.

### Changes in output data
If selected, the columns `fpt_value` (FPT in days) and `fpt_segment` (segment number) of "All tracks" are added; otherwise the input data are returned unchanged. Existing columns with these names are replaced (with a warning in the log).

### Errors and null handling
**Input data:** tracks with fewer than 3 locations, duplicated timestamps or no coordinate reference system are not analysed; the reason is shown in the track table.

**No real peak:** a radius can be entered; at start, a track without a peak uses the peak of all tracks.

**Segmentation:** tracks that cannot be segmented (e.g. shorter than two weeks) are noted in the track table and the log.

### Technical details
- FPT: `fpt()` of `adehabitatLT`, in days. Each track is projected to an azimuthal equidistant projection centred on the track, so that the radius is a true distance in metres. The FPT of all tracks for the 50 radii is calculated once at start, so choosing another candidate needs no new calculation.
- Radius: variance of log(FPT) for each radius (as `varlogfpt()`).
- Segmentation: `segmentation()` (log10 FPT, `sameSigma = TRUE`, `subsample = FALSE`), `chooseseg_lavielle()` and `segment()` of `segclust2d`. Minimum segment length one week (`lmin = 168` locations for hourly data, converted for each track from its median sampling interval, at least 5 locations); at most 12 segments per year. Each segmentation is kept, so a track is segmented again only for a new radius. Time and memory grow quickly with the number of locations, most of all for "All tracks".
- Maps: land from `rnaturalearth` / `rnaturalearthdata`, projected like the tracks (azimuthal equidistant, centred on the data).
