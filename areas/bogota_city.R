# Study area: urban Bogotá (Colombia). Loaded by processing/config.R when
# STUDY = "bogota_city". Settings not given here keep the defaults in
# processing/config.R.

AREA_NAME <- "bogota_city"               # output file names
# OSM relation 7426387 "Bogotá ciudad": the urban part of the Distrito
# Capital, without the rural south (Sumapaz); 393.6 km²
POLYGON <- "data/bogota_urban.geojson"
NETWORK_BUFFER_M <- 2000                 # keep connections across the edge

PBF_REGION <- "Colombia"                 # Geofabrik extract
PBF_PROVIDER <- "geofabrik"
CRS_M <- 3116                            # MAGNA-SIRGAS / Colombia Bogotá zone

# km/h where maxspeed is missing: the generic table fits Colombia (50 km/h
# general urban limit)
SPEEDS <- default_speeds
TURN_PARAMS <- osrm_turn_params(left_hand = FALSE)  # right-hand traffic
