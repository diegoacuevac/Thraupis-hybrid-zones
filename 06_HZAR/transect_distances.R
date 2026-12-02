setwd("./")   # folder with epis-saya.csv; outputs are written here
getwd()
list.files()

##### Build transect and points #####
# Diego Cueva - 23 April 2026

# setwd("path/to/your/directory")
# getwd()

# Install packages
install.packages("geosphere")
library(geosphere)

# To choose the starting point I type "Montevideo, Montevideo Department, Uruguay" in Google Earth and 
# round the coordinate to 2 decimals. For the final point I did the same but
# chose "saravena, arauca, colombia"

# Coordinates in (lon, lat) format
start <- c(-56.19, -34.91)  # Montevideo
end   <- c(-71.87,  6.96)   # Saravena

# Great circle with 492 points (including start and end points)
points <- gcIntermediate(start, end, n = 490, addStartEnd = TRUE)
# n = 490 intermediate points + start + end = 492 points in total
# 492 points give an average distance of 10.01 km between points.

points <- as.data.frame(points)

for (p in 1:nrow(points)) {
  coord0 <- c(points$lon[1], points$lat[1])
  coordC <- c(points$lon[p], points$lat[p])
  points$dist_km[p] <- round(distVincentyEllipsoid(coord0, coordC) / 1000, 0)
}

head(points)
# Build data frame
transect <- data.frame(
  pto     = 0:491,
  lon     = points[, 1],
  lat     = points[, 2],
  dist_km = points[, 3]
)

head(transect)
tail(transect)

##### Measure distance between points #####

# Example in meters:
# IMPORTANT: Coordinates must be in the format (longitude, latitude) for geosphere functions
# coord1 <- c(-56.19, -34.91) # Montevideo
# coord2 <- c(-71.87, 6.96) # Saravena
# dist_m <- distVincentyEllipsoid(coord1, coord2) # Distance in m
# dist_km <- round(dist_m / 1000, 0) # Convert to km and round without decimals

write.csv(transect, "transect.csv", row.names = FALSE)
transect <- read.csv("transect.csv")
thraupis <- read.csv("epis-saya.csv", header = TRUE)
head(thraupis)
tail(thraupis)

for (i in 1:nrow(thraupis)) {
  coordS <- c(thraupis$lon[i], thraupis$lat[i])
  print(coordS)
}

head(thraupis)
tail(thraupis)

##### Made with Claude - Start#####
results <- lapply(1:nrow(thraupis), function(i) {
  # Coordinates of individual i (lon, lat)
  coord_sp <- c(thraupis$lon[i], thraupis$lat[i])
  # Matrix of transect coordinates
  coords_transect <- cbind(transect$lon, transect$lat)
  # Distances to all transect points (in km)
  dists <- round(distVincentyEllipsoid(coord_sp, coords_transect) / 1000, 0)
  # Index of the closest point
  idx_min <- which.min(dists)
  # Return pto (transect point number) and dist_km
  list(
    pto_tra  = transect$pto[idx_min],
    dist_tra = transect$dist_km[idx_min]
  )
})
# Add the columns to thraupis
thraupis$pto_tra  <- sapply(results, `[[`, "pto_tra")
thraupis$dist_tra <- sapply(results, `[[`, "dist_tra")
##### Made with Claude - end #####

head(thraupis)
tail(thraupis)

write.csv(thraupis, file = "transect_thraupis.csv", row.names = FALSE)