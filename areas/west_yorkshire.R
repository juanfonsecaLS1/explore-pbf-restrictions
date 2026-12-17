# Study area: West Yorkshire (UK), to test how transferable the workflow is.
# Loaded by processing/config.R when STUDY = "west_yorkshire". Settings not
# given here keep the defaults in processing/config.R.

AREA_NAME <- "west_yorkshire"            # output file names
# County boundary: OSM relation 14212258, West Yorkshire Combined Authority
# (2,029 km²), exported from the extract below
POLYGON <- "data/west_yorkshire.geojson"
# The Geofabrik extract only reaches a little past the county boundary, so
# the buffer adds roads only as far as the extract goes
NETWORK_BUFFER_M <- 2000

PBF_REGION <- "West Yorkshire"           # Geofabrik extract, ~49 MB
PBF_PROVIDER <- "geofabrik"
CRS_M <- 27700                           # British National Grid

# km/h where maxspeed is missing. UK limits are in mph (parse_maxspeed()
# converts "30 mph"); urban or rural is not known per road, so these are
# rough built-up / single-carriageway values (mph in comments)
mph <- 1.609344
SPEEDS <- c(
  motorway = 70, motorway_link = 40, trunk = 50, trunk_link = 30,
  primary = 40, primary_link = 30, secondary = 30, secondary_link = 30,
  tertiary = 30, tertiary_link = 30, unclassified = 30, residential = 30,
  living_street = 10, service = 15, track = 15, road = 30
) * mph
rm(mph)
TURN_PARAMS <- osrm_turn_params(left_hand = TRUE)   # left-hand traffic
