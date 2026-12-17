# Study area: small test polygon in Bogotá (Colombia), used to check that the
# pipeline routes correctly. Loaded by processing/config.R when
# STUDY = "bogota_test" (the default). Settings not given here keep the
# defaults in processing/config.R.

AREA_NAME <- "bogota"                    # output file names
POLYGON <- "data/bogota_poly.geojson"    # 18.7 km²
NETWORK_BUFFER_M <- 0

PBF_REGION <- "Colombia"                 # Geofabrik extract
PBF_PROVIDER <- "geofabrik"
CRS_M <- 3116                            # MAGNA-SIRGAS / Colombia Bogotá zone

# km/h where maxspeed is missing: the generic table fits Colombia (50 km/h
# general urban limit)
SPEEDS <- default_speeds
TURN_PARAMS <- osrm_turn_params(left_hand = FALSE)  # right-hand traffic
