
# 🏞️🐟 Artisanal fishing-based analysis of ichthyofauna populations in Sipacate-Naranjo National Park, Guatemala

### Spatial-Ecology-in-R-exam 2026
#### Molinari Eros
#### In collaboration with Prof Francisco Polancho and Jabel Gomez

# 📑 Introduction

Conducted across four sites—La Pampa, El Nance, Bocabarra, and El Paredón Buena Vista—this study uses artisanal fishing effort to compare ichthyofauna assemblages across locations, to assess population maintenance in Sipacate-Naranjo National Park, Guatemala.

 > Study area
<img width="800" height="600" alt="Image_exam" src="https://github.com/erosmolinari3-ui/Image-exam/blob/main/Maps%20of%20Sipacate.jpg"/>

>[!NOTE]
> Image made with Google Earth Pro

# 🎯 Objective: main question
Is the diversity of the ichthyofauna at Sipacate-Naranjo better explained by mangrove cover (NDVI) or by marine connectivity along the gradient toward the river mouth (species turnover between the inlet and the outlet)?
## Hypothesis
Higher CPUE near the estuary mouth, with greater success using trammel nets and cast nets. Larger sizes are expected near the estuary mouth, as the estuarine area serves as a nursery and a "fattening" (growth) zone.
# 🛰️ Dataset and temporal assest
- Data where collected in the Sipacate - Naranjo park from july 2026 to november 2026 thanks to the collaboration of Wildlife Conservation Society WCS of Guatemala
- from may to november in this tropical area is identified as rainy season

[Sentinel 2 example in Google Earth Engine]([https://code.earthengine.google.com/?scriptPath=Examp%3ADatasets%2FLANDSAT%2FLANDSAT_LC08_C02_T1&hl=it](https://code.earthengine.google.com/?scriptPath=Examples%3ADatasets%2FCOPERNICUS%2FCOPERNICUS_S2_SR_HARMONIZED&hl=it))

# 💻 Code analysis and project development in R

library charge
``` r
library(terra)
library(imageRy)
library(readxl)
library(dplyr)
library(tidyr)
library(stringr)
library(ggplot2)
library(vegan)
library(viridis)
library(spatstat)
```
Import data with `setwd()`:
``` r
sipa <- rast("C:/Users/erosm/Downloads/sipacateE.tif")
plot(sipa)
getwd()
list.files()
```
To make sure that "Base de datos .xlsx" is in the working directory 
``` r
file_path <- "Base de datos .xlsx"
raw <- read_excel(file_path, sheet = "Base de datos total")
verifichiamo un'immagine preliminare con le bande True colors (colori reali):
``` 

``` r
im.multiframe(1,2)
im.plotRGB(lago15, r=3, g=2, b=1)
im.plotRGB(lago25, r=3, g=2, b=1)

```
Multivariate analysis (PCA,NMDS,PERMANOVA)
``` r
set.seed(42)
# Trasformazione Hellinger per ridurre il peso delle specie iper-abbondanti
comm_hell <- decostand(comm_mat, method = "hellinger")

# PCA per singolo punto (con vegan::rda senza vincoli)
pca_per_punto <- lapply(split(comm_hell, meta$punto), rda)
print(pca_per_punto)

# Plot rapido delle PCA per punto (solo gruppi con >= 2 righe per evitare errori grafici)
for (nm in names(pca_per_punto)) {
  if (nrow(pca_per_punto[[nm]]$CA$u) >= 2) {
    plot(pca_per_punto[[nm]], main = paste("PCA (Hellinger) -", nm))
  }
}

# NMDS su dissimilarità di Bray-Curtis
nmds <- metaMDS(comm_hell, distance = "bray", k = 2, trymax = 100)
cat("Stress NMDS:", nmds$stress, "\n")

nmds_scores <- as.data.frame(scores(nmds, display = "sites")) %>%
  bind_cols(meta)

p_nmds <- ggplot(nmds_scores, aes(x = NMDS1, y = NMDS2, color = punto, shape = arte)) +
  geom_point(size = 4, alpha = 0.9) +
  scale_color_viridis_d(option = "turbo") +
  theme_minimal(base_size = 13) +
  labs(
    title = "NMDS Fish community per site and type of fishing",
    subtitle = paste0("Transformation Hellinger | Bray-Curtis | Stress = ", round(nmds$stress, 3)),
    color = "Site",
    shape = "Type of fishing"
  )
print(p_nmds)

# PERMANOVA (effetto di Sito e Arte di pesca sulla composizione specifica)
perm <- adonis2(comm_hell ~ punto + arte, data = meta, method = "bray", permutations = 999)
print(perm)
``` 
<img width="800" height="600" alt="Image_exam" src="https://github.com/erosmolinari3-ui/Image-exam/blob/main/NMDS.jpeg"/>

aboundance analysis:
``` r
# 8.1 Coordinate GPS dei siti (in gradi decimali, EPSG:4326)
coords_punti <- tibble::tribble(
  ~punto,        ~lon,       ~lat,
  "Pampa",       -91.134242, 13.921360,
  "El Nance",    -91.114217, 13.920797,
  "Bocabarra",   -91.087583, 13.918905,
  "Parcela 1",   -91.074325, 13.922290,
)

# 8.2 Riepilogo abbondanza e biomassa per sito + join con coordinate
dens_df <- df %>%
  filter(!arte %in% c("Extra")) %>%
  group_by(punto) %>%
  summarise(
    abbondanza = n(),
    biomassa_gr = sum(peso_gr, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  left_join(coords_punti, by = "punto") %>%
  filter(!is.na(lon), !is.na(lat))

# 8.3 Finestra spaziale (owin) basata sull'estensione del raster sipa (o sui punti)
ext_sipa <- ext(sipa)
win <- owin(
  xrange = c(ext_sipa[1], ext_sipa[2]),
  yrange = c(ext_sipa[3], ext_sipa[4])
)

# 8.4 Creazione oggetto ppp (Point Pattern) con pesi = abbondanza e biomassa
ppp_abb <- ppp(
  x = dens_df$lon,
  y = dens_df$lat,
  window = win,
  marks = dens_df$abbondanza
)

# 8.5 Mappa di densità (Kernel Density pesata per abbondanza)
# sigma controlla lo smoothing (in gradi decimali; 0.01 ~ 1.1 km)
dmap_abb <- density(ppp_abb, weights = marks(ppp_abb), sigma = 0.01)

# Palette colori (come in 1 Population density.R)
cl <- colorRampPalette(c("blue", "cyan", "yellow", "red"))(100)

# Plot singolo: densità + punti campionati
plot(dmap_abb, main = "Capture density (aboundance) - Sipacate-Naranjo", col = cl)
points(ppp_abb, pch = 19, cex = 1.2, col = "black")
text(dens_df$lon, dens_df$lat, labels = dens_df$punto, pos = 3, cex = 0.85, font = 2)

# 8.6 Confronto multiframe (2 righe, 1 colonna): Abbondanza vs NDVI (da sipa)
# Nota: verifica quali bande sono Red (B4) e NIR (B8) in sipacateE.tif
ndvi <- (sipa[["B8"]] - sipa[["B4"]]) / (sipa[["B8"]] + sipa[["B4"]])

par(mfrow = c(1, 2))
plot(ndvi, main = "NDVI - Sipacate-Naranjo", col = viridis(100))
points(dens_df$lon, dens_df$lat, pch = 19, col = "red", cex = 1.1)

plot(dmap_abb, main = "Capture density (aboundance) - Sipacate-Naranjo", col = cl)
points(ppp_abb, pch = 19, cex = 1.1, col = "black")
par(mfrow = c(1, 1)) # ripristina layout singolo
```

<img width="1000" height="600" alt="Image_exam" src="https://github.com/erosmolinari3-ui/Image-exam/blob/main/relation%20ndvi%20and%20aboundace.jpeg"/>

# 📊 Results and Discussion


Rejmánková, E., et al. Spatiotemporal dynamics of cyanobacterial blooms in Lake Atitlán, Guatemala. (Ecological Applications).
