setwd("./")   # folder with epis-saya.csv; outputs are written here
getwd()
list.files()

##### Construcción transecto y puntos #####
# Diego Cueva - 23 April 2026

# setwd("path/to/your/directory")
# getwd()

# Install packages
install.packages("geosphere")
library(geosphere)

# To chose the starting point I type "Montevideo, Montevideo Department, Uruguay" in Google Earth and 
# round the coordinate to 2 decimals. For the final point I did the same but
# choose "saravena, arauca, colombia"

# Coordenadas en formato (lon, lat)
start <- c(-56.19, -34.91)  # Montevideo
end   <- c(-71.87,  6.96)   # Saravena

# Great Circle con 492 puntos (incluye punto inicial y final)
puntos <- gcIntermediate(start, end, n = 490, addStartEnd = TRUE)
# n = 492 puntos intermedios + inicio + fin = 492 puntos totales
# 492 puntos dan uan distancia promedio de 10.01km entre puntos.

puntos <- as.data.frame(puntos)

for (p in 1:nrow(puntos)) {
  coord0 <- c(puntos$lon[1], puntos$lat[1])
  coordC <- c(puntos$lon[p], puntos$lat[p])
  puntos$dist_km[p] <- round(distVincentyEllipsoid(coord0, coordC) / 1000, 0)
}

head(puntos)
# Construir data frame
transect <- data.frame(
  pto     = 0:491,
  lon     = puntos[, 1],
  lat     = puntos[, 2],
  dist_km = puntos[, 3]
)

head(transect)
tail(transect)

##### Mesure distance between points #####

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
  # Coordenadas del individuo i (lon, lat)
  coord_sp <- c(thraupis$lon[i], thraupis$lat[i])
  # Matriz de coordenadas del transecto
  coords_transect <- cbind(transect$lon, transect$lat)
  # Distancias a todos los puntos del transecto (en metros)
  dists <- round(distVincentyEllipsoid(coord_sp, coords_transect) / 1000, 0)
  # Índice del punto más cercano
  idx_min <- which.min(dists)
  # Retornar pto y dist_km del transecto
  list(
    pto_tra  = transect$pto[idx_min],
    dist_tra = transect$dist_km[idx_min]
  )
})
# Agregar las columnas a thraupis
thraupis$pto_tra  <- sapply(results, `[[`, "pto_tra")
thraupis$dist_tra <- sapply(results, `[[`, "dist_tra")
##### Made with Claude - end #####

head(thraupis)
tail(thraupis)

write.csv(thraupis, file = "transect_thraupis.csv", row.names = FALSE)