setwd("./")   # folder with epis-saya.csv; outputs are written here
getwd()
list.files()

##### Build the transect #####
# Diego Cueva - 23 April 2026

# Install package
install.packages("geosphere")
library(geosphere)

# Transect ends: Google Earth coordinates of Montevideo (Uruguay) and Saravena (Arauca,
# Colombia), rounded to 2 decimals. geosphere uses (lon, lat) order.
start <- c(-56.19, -34.91)  # Montevideo
end   <- c(-71.87,  6.96)   # Saravena

# Great circle with 492 points (490 + start and end), ~10.01 km apart
points <- gcIntermediate(start, end, n = 490, addStartEnd = TRUE)

points <- as.data.frame(points)

# Distance (km) of each point from the start
for (p in 1:nrow(points)) {
  coord0 <- c(points$lon[1], points$lat[1])
  coordC <- c(points$lon[p], points$lat[p])
  points$dist_km[p] <- round(distVincentyEllipsoid(coord0, coordC) / 1000, 0)
}

head(points)

# Transect table (pto = point number)
transect <- data.frame(
  pto     = 0:491,
  lon     = points[, 1],
  lat     = points[, 2],
  dist_km = points[, 3]
)

head(transect)
tail(transect)

##### Assign each individual to its closest transect point #####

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

##### Made with Claude - start #####
results <- lapply(1:nrow(thraupis), function(i) {
  # Coordinates of the individual
  coord_sp <- c(thraupis$lon[i], thraupis$lat[i])
  # Transect coordinates
  coords_transect <- cbind(transect$lon, transect$lat)
  # Distance (km) to every transect point
  dists <- round(distVincentyEllipsoid(coord_sp, coords_transect) / 1000, 0)
  # Closest point
  idx_min <- which.min(dists)
  # Its number and distance from the start
  list(
    pto_tra  = transect$pto[idx_min],
    dist_tra = transect$dist_km[idx_min]
  )
})
# Add the results to the table
thraupis$pto_tra  <- sapply(results, `[[`, "pto_tra")
thraupis$dist_tra <- sapply(results, `[[`, "dist_tra")
##### Made with Claude - end #####

head(thraupis)
tail(thraupis)

write.csv(thraupis, file = "transect_thraupis.csv", row.names = FALSE)