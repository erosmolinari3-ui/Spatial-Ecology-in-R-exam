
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


Importazione dei dati tramite `setwd()`:
``` r
setwd("~C:\\Users\\erosm\\Downloads\\")
getwd()
list.files()
```
Dati importati via `rast()`:
``` r
lago15 <- rast("C:/Users/erosm/Downloads/amatitlan_2015.tif")
lago20 <- rast("C:/Users/erosm/Downloads/amatitlan_2020.tif")
lago25 <- rast("C:/Users/erosm/Downloads/amatitlan_2025.tif")
```

verifichiamo un'immagine preliminare con le bande True colors (colori reali):

``` r
im.multiframe(1,2)
im.plotRGB(lago15, r=3, g=2, b=1)
im.plotRGB(lago25, r=3, g=2, b=1)

```
![prepost](https://cdn.jsdelivr.net/gh/erosmolinari3-ui/immagini-esame@main/pre%20post.jpeg)

> lago di Atitlan con bande True Colors, a sx 2015 a dx 2025

Analizziamo la distribuzione spettrale delle frequenze per verificare la consistenza radiometrica dei sensori tra il 2015 e il 2025:
``` r
im.multiframe(2,4)
hist(values(lago15[[1]]), freq = FALSE, xlim = c(0, 30000),ylim = c(0, 0.00045), main="Istogramma Blue 2015", col="blue")
hist(values(lago15[[2]]), freq = FALSE, xlim = c(0, 30000),ylim = c(0, 0.00045), main="Istogramma Green 2015", col="green")
hist(values(lago15[[3]]), freq = FALSE, xlim = c(0, 30000),ylim = c(0, 0.00045), main="Istogramma red 2015", col="red")
hist(values(lago15[[3]]), freq = FALSE, xlim = c(0, 30000),ylim = c(0, 0.00045), main="Istogramma NIR 2015", col="purple")


hist(values(lago25[[1]]), freq = FALSE, xlim = c(0, 30000),ylim = c(0, 0.00045), main="Istogramma Blue 2025", col="blue")
hist(values(lago25[[2]]), freq = FALSE, xlim = c(0, 30000),ylim = c(0, 0.00045), main="Istogramma Green 2025", col="green")
hist(values(lago25[[3]]), freq = FALSE, xlim = c(0, 30000),ylim = c(0, 0.00045), main="Istogramma red 2025", col="red")
hist(values(lago25[[3]]), freq = FALSE, xlim = c(0, 30000),ylim = c(0, 0.00045), main="Istogramma NIR 2025", col="purple")

```
![ISTO](https://cdn.jsdelivr.net/gh/erosmolinari3-ui/immagini-esame@main/istogramma.jpeg)

> Istogrammi di consistenza radiometrica, confronto tra 2015 e 2025

Metto in plot le singole bande per verificare le bande NIR e RBG in maniera grafica
``` r
im.multiframe(2,4) # Visualizzare un pannello grafico con 2 righe e 4 colonne
plot(lago15[[1]], col = magma(100), main = "Pre - blue") 
plot(lago15[[2]], col = magma(100), main = "Pre - Green")
plot(lago15[[3]], col = magma(100), main = "Pre - red")
plot(lago15[[4]], col = magma(100), main = "Pre - NIR")

plot(lago25[[1]], col = magma(100), main = "Post - blue")
plot(lago25[[2]], col = magma(100), main = "Post - Green")
plot(lago25[[3]], col = magma(100), main = "Post - red")
plot(lago25[[4]], col = magma(100), main = "Post - NIR")

``` 
![BANDE](https://cdn.jsdelivr.net/gh/erosmolinari3-ui/immagini-esame@main/prepost.jpeg)
> Si notano cambiamenti principalmente intorno alle zone di costa come le bande RGB vengano assorbite, determinando un graduale cambiamento a zone antropizzate o di suolo nudo

### Calcolo degli indici DVI e NDVI usati per vedere il **land-use change**

formula:

$$
NDVI = \frac{NIR - RED}{NIR + RED}
$$

``` r

dvi15 <- lago15[[4]] - lago15[[3]]
dvi20 <- lago20[[4]] - lago20[[3]]
dvi25 <- lago25[[4]] - lago25[[3]]

ndvi15 <- (lago15[[4]] - lago15[[3]]) / (lago15[[4]] + lago15[[3]])
ndvi20 <- (lago20[[4]] - lago20[[3]]) / (lago20[[4]] + lago20[[3]])
ndvi25 <- (lago25[[4]] - lago25[[3]]) / (lago25[[4]] + lago25[[3]])
diff_ndvi<-(ndvi15-ndvi25)

``` 
PLOT LAND USE/LAND COVER CHANGE (NDVI)

``` r
im.multiframe(2,2)
plot(ndvi15, col=viridis(100), range =c(0,1), main = "Stato Vegetazione Atitlan 2015 (NDVI)")
plot(ndvi20, col=viridis(100), range =c(0,1), main = "Stato Vegetazione Atitlan 2020 (NDVI)")
plot(ndvi25, col=viridis(100), range =c(0,1), main = "Stato Vegetazione Atitlan 2025 (NDVI)")
plot(diff_ndvi, col=viridis(100), range =c(0,1), main = "Differenza 2015-2025 Atitlan (NDVI)")

``` 

![STATO VEGETAZ ATITLAN DEF](https://cdn.jsdelivr.net/gh/erosmolinari3-ui/immagini-esame@main/atindvi.jpeg)

> Stato vegetazionale intorno al lago di Atitlan

![vegetazione amatitlan](https://cdn.jsdelivr.net/gh/erosmolinari3-ui/immagini-esame@main/amandvi.jpeg)

> Stato vegetazionale intorno al lago di Amatitlan

### Calcolo Surface Algae Bloom Index (SABI)

Surface Algae Bloom Index (SABI) serve a evidenziare e mappare le fioriture algali galleggianti (cianobatteri) e la vegetazione costiera. Sfrutta le bande vicine all'infrarosso e allo spettro del visibile per evidenziare le fioriture algali (Alawadi et al.). 

formula:

$$
SABI = \frac{NIR - RED}{GREEN + BLUE}
$$

Inizialmente ho isolato il Lago (mascheramento NDWI) e calcolato il Surface Algae bloom index (**SABI**)

L'NDWI (Normalized Difference Water Index) sfrutta il Verde (riflesso dall'acqua) e il NIR (assorbito dall'acqua).
I valori > 0 indicano l'acqua. I valori < 0 indicano la terraferma.

``` r
ndwi15 <- (lago15[[2]] - lago15[[4]]) / (lago15[[2]] + lago15[[4]])
ndwi20 <- (lago20[[2]] - lago20[[4]]) / (lago20[[2]] + lago20[[4]])
ndwi25 <- (lago25[[2]] - lago25[[4]]) / (lago25[[2]] + lago25[[4]])
``` 
Creiamo le maschere: diciamo a R "Trova tutti i pixel dove l'NDWI è > 0 , cioè acqua pura"

``` r
maschera_acqua15 <- ndwi15 > 0
maschera_acqua20 <- ndwi20 > 0
maschera_acqua25 <- ndwi25 > 0
```
> Osservando i risultati che vedremo in seguito del **decadimento spaziale dell'eutrofizzazione** con maschera_acqua(15,20,25) = 0, decido di porre i valori 0 come NA per non falsare il raggruppamento del poligono e alterare i dati
``` r
# Trasforma tutti i valori 0 (FALSE, la terra) in NA
maschera_acqua15[maschera_acqua15 == 0] <- NA
maschera_acqua20[maschera_acqua20 == 0] <- NA
maschera_acqua25[maschera_acqua25 == 0] <- NA

``` 
CALCOLARE IL SABI (Surface Algal Bloom Index)
Il SABI è sensibile alla clorofilla e ai cianobatteri in superficie.
Formula: (NIR - Red) / (Blue + Green)

``` r
sabi15 <- (lago15[[4]] - lago15[[3]]) / (lago15[[1]] + lago15[[2]])
sabi20 <- (lago20[[4]] - lago20[[3]]) / (lago20[[1]] + lago20[[2]])
sabi25 <- (lago25[[4]] - lago25[[3]]) / (lago25[[1]] + lago25[[2]])
``` 

STEP 3: APPLICARE LA MASCHERA 
tolgo la terraferma dal calcolo delle alghe, mantenendo solo l'acqua

``` r
sabi15_solo_lago <- mask(sabi15, maschera_acqua15, maskvalue=FALSE)
sabi20_solo_lago <- mask(sabi20, maschera_acqua20, maskvalue=FALSE)
sabi25_solo_lago <- mask(sabi25, maschera_acqua25, maskvalue=FALSE)
diff_sabi<-(sabi15_solo_lago-sabi25_solo_lago)
``` 

Creiamo una palette idonea che permetta di verificare anche il più minimo cambiamento nei 10 anni sempre rimanendo in linea con colori visibili a tutti: 

``` r
palette <- colorRampPalette(brewer.pal(11, "PuOr"))(10)
```

``` r
im.multiframe(2,2)
plot(sabi15_solo_lago, col = viridis(10), range = c(-0.06, 0.06), main = "Bloom Algali 2015 Atitlan (SABI)")
plot(sabi20_solo_lago, col = viridis(10), range = c(-0.06, 0.06), main = "Bloom Algali 2020 Atitlan (SABI)")
plot(sabi25_solo_lago, col = viridis(10), range = c(-0.06, 0.06), main = "Bloom Algali 2025 Atitlan (SABI)")
plot(diff_sabi, col =palette, range = c(-0.06, 0.06), main = "Differenza 2015-2025 Atitlan (SABI)")

```

![BLOOM ATITLAN](https://cdn.jsdelivr.net/gh/erosmolinari3-ui/immagini-esame@main/blooma.jpeg)

> Situazione fioritura algale Atitlan

![BLOOM AMATITLAN](https://cdn.jsdelivr.net/gh/erosmolinari3-ui/immagini-esame@main/bloomatit.jpeg)

> Situazione fioritura algale Atitlan

## Decadimento Spaziale dell'Eutrofizzazione

Per validare e quantificare la relazione ecologica tra l'uso del suolo circostante e lo stato trofico delle acque lacustri, ho integrato l'analisi visiva con una modellizzazione della distanza spaziale dal fattore di disturbo (la linea di costa).

``` r
library(ggplot2)

# Estrazione del confine vettoriale del lago (shoreline) ed esclusione automatica della terraferma (NA)
confini_lago <- as.polygons(maschera_acqua25)
linea_costa  <- as.lines(confini_lago)

# Calcolo delle distanze continue (distanza di tutti i pixel della mappa dalla linea di costa)
dist_raster <- distance(sabi25_solo_lago, linea_costa)
dist_lago <- mask(dist_raster, maschera_acqua25)

# Estrazione dei valori per l'analisi statistica in R con ggplot2 eliminando i valori NA
df_spaziale <- data.frame(
  Distanza = as.numeric(values(dist_lago)),
  SABI_2015 = as.numeric(values(sabi15_solo_lago)),
  SABI_2025 = as.numeric(values(sabi25_solo_lago))
)
df_spaziale <- df_spaziale[complete.cases(df_spaziale), ]

#settiamo la nostra randomizzazione per renderla replicabile
set.seed(42)        #la risposta a tutto

# Campionamento statistico e reshaping in formato lungo per ggplot
df_sub <- df_spaziale[sample(1:nrow(df_spaziale), 5000), ]
df_long <- data.frame(
  Distanza = rep(df_sub$Distanza, 2),
  SABI = c(df_sub$SABI_2015, df_sub$SABI_2025),
  Anno = rep(c("2015", "2025"), each = nrow(df_sub))
)
  ```

### Plotting del modello di regressione locale LOESS (Locally Estimated Scatterplot Smoothing) per adattare un modello di decadimento non lineare

``` r
ggplot(df_long, aes(x = Distanza, y = SABI, color = Anno)) +
  geom_point(alpha = 0.15, size = 1) +
  geom_smooth(method = "loess", span = 0.5, size = 1.5, se = TRUE) +
  scale_color_manual(values = c("2015" = "deepskyblue3", "2025" = "firebrick2")) +
  labs(
    title = "Decadimento Spaziale dell'Eutrofizzazione (SABI)",
    subtitle = "Confronto multitemporale 2015 vs 2025",
    x = "Distanza dalla linea di costa (metri)",
    y = "Indice SABI"
  ) +
  theme_minimal()
  ```
![decadimento eutro atitlan](https://cdn.jsdelivr.net/gh/erosmolinari3-ui/immagini-esame@main/decadimento%20spaziale%20eutrofizzazione%20amatitlan.jpeg)

Lago di Atitlán: Il decadimento spaziale è perlopiù assente. La curva LOESS del 2025 mostra che, dopo il picco iniziale sulla costa, i valori di SABI rimangono costantemente superiori alla baseline storica del 2015 senza però, essere alti. Questo ci presenta la situazione di un lago con grande capacità tampone (diluizione volumetrica) che protegge il centro del lago per la sua profondità, che però, poco a poco, sta sviluppando una sensibile modificazione data da agenti esterni. 

![decadimento eutro amatitlan](https://cdn.jsdelivr.net/gh/erosmolinari3-ui/immagini-esame@main/dec%20amatitlan.jpeg)

Lago di Amatitlan: Il modello LOESS mostra un nitido decadimento spaziale inshore-offshore. Nel 2025 (curva rossa) si osserva un picco severo di eutrofizzazione confinato nei primi 100/200 metri dalla riva, che decade rapidamente e linearizza verso lo zero man mano che ci si sposta verso le acque aperte (pelagiche) rimanendo però sempre più alto dello 0. A 500 metri circa rimane costante il livello nel 2025 evidenziando una netta separazione tra ciò che avveniva nel 2015, derivato dalla capacità del corpo d'acqua di diffondere le sostanze in acque più prossimali. L'intero volume d'acqua, a causa della scarsa profondità e della sempre più forte pressione antropica, è saturo di nutrienti, determinando una fioritura sistemica diffusa.

# 📊 DISCUSSIONE DEI RISULTATI

### 🏔️ LAGO DI ATITLAN

<img width="800" height="600" alt="immagini_esame" src="https://github.com/erosmolinari3-ui/immagini-esame/blob/main/bbbbbbbb.jpeg" />

> dati plottati con altra scala di valori per il daltonismo "cividis"

In questi 10 anni i livelli di fioritura algale si sono espansi dalle sponde a tutto il lago. Analizzando le zone di sponda si può notare che le fioriture algali si sono espanse in modo concentrico negli anni, muovendosi verso il centro dello specchio d'acqua (zone naturalmente meno antropizzate). Analizzando i plot del LULC si denota subito un incremento di zone antropizzate con progressiva trasformazione di zone vegetazionali, seppur con basso indice NDVI a favore di zone di insediamento o altro utilizzo. Questi fenomeni causano dilavamento di sedimenti intorno al lago che innesca processi di instabilità ecologica in un lago storicamente oligotrofico (caratteristica derivata dalla sua profondità). Tuttavia l'impatto ad ora è di lieve/moderata entità questo può permettere di sviluppare piani per il ripristino di livelli più tollerati.


### 🌾 LAGO DI AMATITLAN

<img width="800" height="600" alt="immagini_esame" src="https://github.com/erosmolinari3-ui/immagini-esame/blob/main/amati.jpeg" />

> dati plottati con altra scala di valori per il daltonismo "cividis"

Nel 2015 il lago mostrava fioriture algali acute confinate nella porzione terminale est, probabilmente legata a uno scarico puntiforme; salvo alcune zone più separate dalla costa si verificavano già importanti fenomeni di blooming algale. Nel 2025, in concomitanza con l'aumento dell'impatto antropico e agricolo visibile dall'NDVI su tutto il bacino , il fenomeno è cambiato: non abbiamo più l'evento di grande entità isolato nella coda, ma l'intero specchio d'acqua ha subito un incremento sistematico e omogeneo dei valori di SABI. Il lago è diventato ecologicamente ancora più instabile a causa della costante immissione di nutrienti/inquinanti dal suolo circostante.

📚 RIFERIMENTI BIBLIOGRAFICI

Rejmánková, E., et al. Spatiotemporal dynamics of cyanobacterial blooms in Lake Atitlán, Guatemala. (Ecological Applications).
