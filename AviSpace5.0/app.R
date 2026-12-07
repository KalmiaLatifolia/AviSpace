#
# Avispace version 5.0
# 7 Dec 2026
# Compared to version 4.0, this version uses the outputs of the revised analysis
# (fullProtocol.R): PCA of 91 variables at 588 sites (150 m buffer), 4-D
# acoustic-use space (90% highest-density region of a weighted kernel density on
# PC1-PC4), PC1 x PC2 and PC3 x PC4 polygons for display, and full eBird
# breeding ranges in an equal-area projection (EPSG:6933). Species and variable
# columns are found by name instead of by position.

library(shiny)
library(shinythemes)
library(ggplot2)
library(dplyr)
library(tidyr)
library(purrr)
library(sf)
library(factoextra)
library(rnaturalearth)
library(rnaturalearthdata)
library(readxl)

# working directory (for trial only) -------------------------------------------
#setwd("/Users/lauraberman/Library/CloudStorage/OneDrive-NationalUniversityofSingapore/Documents/Wisconsin/Townsend Lab/Traits and acoustics/AviSpace_GitHub/AviSpace5.0")


# read in data -----------------------------------------------------------------
traitsPCA <- readRDS("traitsPCA_buffer150m_20261120.rds")            # prcomp, 91 variables
siteData <- readRDS("sitePCA_buffer150m_20261120.rds")               # detection rates, variables, landcover and PC scores; same rows as traitsPCA$x
polygonsPC12 <- readRDS("speciesPolygons_PC12_buffer150m_20261120.rds")
polygonsPC34 <- readRDS("speciesPolygons_PC34_buffer150m_20261120.rds")
speciesAreas <- read.csv("speciesAreas_buffer150m_20261123.csv", check.names = FALSE)
nicheRangeOverlap <- readRDS("nicheRangeOverlaps_allBuffersExtents_20261124.rds")[["buffer150m_full"]] # main dataset
speciesRanges <- readRDS("speciesRanges_breeding_EPSG6933_20261123.rds")
variableMetadata <- read_excel("S2_Biocube_variables.xlsx", sheet = "Biocube_variables")
stopifnot(nrow(siteData) == nrow(traitsPCA$x))


# name vars --------------------------------------------------------------------
# the 89 analysis species are the species in the pairwise overlaps
analysisSpecies <- sort(unique(c(nicheRangeOverlap$species1, nicheRangeOverlap$species2)))
stopifnot(all(analysisSpecies %in% names(siteData)))
# the 91 PCA variables, labelled with their descriptions from table S2
spatVars <- rownames(traitsPCA$rotation)
stopifnot(all(spatVars %in% names(siteData)))
varDescription <- variableMetadata$Description[match(spatVars, variableMetadata$`Variable Name`)]
varDescription <- sub("; mean of the valid.*", " (mean)", varDescription)               # foliar traits
varDescription <- sub("; standard deviation of the valid.*", " (SD)", varDescription)
varDescription <- sub(";.*", "", varDescription)                                        # short name only
spatVarChoices <- setNames(spatVars, paste0(varDescription, " (", spatVars, ")"))
spatVarChoices <- spatVarChoices[order(names(spatVarChoices))]

# 4-D volume of each species' acoustic-use space
volumes <- speciesAreas %>%
  filter(species %in% analysisSpecies) %>%
  dplyr::select(species, nSites, volume4D)

# breeding range area of each species (km2, full range)
rangeAreas <- bind_rows(
  dplyr::select(nicheRangeOverlap, species = species1, range_area_km2 = range_area1_km2),
  dplyr::select(nicheRangeOverlap, species = species2, range_area_km2 = range_area2_km2)) %>%
  distinct(species, .keep_all = TRUE)

# breeding ranges simplified to 5 km for display only (areas and overlaps come from nicheRangeOverlap)
speciesRanges <- speciesRanges %>%
  filter(species %in% analysisSpecies) %>%
  st_simplify(dTolerance = 5000) %>%
  st_make_valid()
northAmerica <- ne_countries(scale = "medium", continent = "North America", returnclass = "sf")

# landcover labels: mean PC1/PC2 of the sites in each group (as in fullProtocol section 14)
lc_label <- function(lc) dplyr::case_when(
  grepl("Oak", lc)           ~ "Oak",   # checked first: "Blue Oak-Foothill Pine" counts as oak
  grepl("Pine", lc)          ~ "Pine",
  grepl("Mixed Conifer", lc) ~ "Mixed Conifer",
  TRUE                       ~ NA_character_)
lcLabels <- data.frame(traitsPCA$x[, 1:2], label = lc_label(siteData$landcover_type)) %>%
  filter(!is.na(label)) %>%
  group_by(label) %>%
  dplyr::summarise(x = mean(PC1), y = mean(PC2))


# functions --------------------------------------------------------------------
# overlap (%) for a pair, in either order
pair_value <- function(sp1, sp2, col) {
  if (sp1 == sp2) return(100)
  val <- nicheRangeOverlap[[col]][nicheRangeOverlap$species1 == sp1 & nicheRangeOverlap$species2 == sp2]
  if (length(val) == 0) val <- nicheRangeOverlap[[col]][nicheRangeOverlap$species1 == sp2 & nicheRangeOverlap$species2 == sp1]
  val
}

# convert sf POLYGON to data frame for ggplot
sf_to_df <- function(sf_obj) {
  sf::st_geometry(sf_obj) %>%
    sf::st_cast("POLYGON") %>%
    lapply(sf::st_coordinates) %>%
    lapply(as.data.frame) %>%
    bind_rows(.id = "group")
}

# PCA plot with the two species' polygons and their overlap
pca_plot <- function(polys, sp1, sp2, axes) {
  poly1 <- filter(polys, species == sp1)
  poly2 <- filter(polys, species == sp2)
  overlap <- suppressWarnings(st_intersection(st_geometry(poly1), st_geometry(poly2)))
  overlap <- overlap[st_dimension(overlap) == 2]
  p <- fviz_pca_ind(traitsPCA, axes = axes, label = "none", alpha.ind = 0.1) +
    geom_polygon(data = sf_to_df(poly1), aes(x = X, y = Y, group = group), fill = "#25b9be", alpha = 0.6) +
    geom_polygon(data = sf_to_df(poly2), aes(x = X, y = Y, group = group), fill = "#e41a1c", alpha = 0.6)
  if (length(overlap) > 0)
    p <- p + geom_polygon(data = sf_to_df(suppressWarnings(st_collection_extract(overlap, "POLYGON"))),
                          aes(x = X, y = Y, group = group), fill = "#8849a5", alpha = 0.6)
  if (identical(axes, c(1, 2)))
    p <- p + geom_text(data = lcLabels, aes(x = x, y = y, label = label), inherit.aes = FALSE)
  p + coord_equal() +
    theme_minimal() +
    theme(legend.title = element_blank(), legend.position = "bottom") +
    labs(title = "")
}

# breeding range map of the two species and their overlap
range_map <- function(sp1, sp2) {
  range1 <- filter(speciesRanges, species == sp1)
  range2 <- filter(speciesRanges, species == sp2)
  overlap <- suppressWarnings(st_intersection(st_geometry(range1), st_geometry(range2)))
  m <- ggplot() +
    geom_sf(data = northAmerica, fill = "grey40", color = "grey40") +
    geom_sf(data = range1, fill = "#25b9be", color = "#25b9be", alpha = 0.6) +
    geom_sf(data = range2, fill = "#e41a1c", color = "#e41a1c", alpha = 0.6)
  if (length(overlap) > 0 && !all(st_is_empty(overlap)))
    m <- m + geom_sf(data = overlap, fill = "#8849a5", color = "#8849a5", alpha = 0.6)
  m + coord_sf(crs = 4326, xlim = c(-140, -50), ylim = c(5, 70), expand = FALSE) +
    theme_void() +
    theme(legend.position = "none")
}

# box statistics weighted by detection rate (percentiles 5, 25, 50, 75, 95)
weighted_box <- function(x, w) {
  keep <- w > 0 & !is.na(x)
  x <- x[keep]; w <- w[keep]
  o <- order(x); x <- x[o]; cw <- cumsum(w[o]) / sum(w)
  q <- function(p) x[which(cw >= p)[1]]
  data.frame(ymin = q(0.05), lower = q(0.25), middle = q(0.5), upper = q(0.75), ymax = q(0.95))
}

box_plot <- function(birds, var) {
  boxData <- map_dfr(birds, function(sp) cbind(species = sp, weighted_box(siteData[[var]], siteData[[sp]])))
  ggplot(boxData, aes(x = species, ymin = ymin, lower = lower, middle = middle, upper = upper, ymax = ymax)) +
    geom_boxplot(stat = "identity") +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 12)) +
    xlab("") +
    ylab(names(spatVarChoices)[spatVarChoices == var])
}


# UI ###########################################################################

ui <- fluidPage(
  theme = shinytheme("journal"),
  titlePanel(" AviSpace: Avian niche specificity in the Sierra Nevada, USA"),
  h5(" AviSpace is a visualization tool for avian habitat preferences, habitat
     specificity, and overlap in acoustic-use space, based on data from the Sierra
     Nevada Mountains in California, USA. Bird detection rates are plotted in a PCA
     of habitat niche space. Habitat generalists occupy larger acoustic-use spaces,
     while habitat specialists occupy smaller ones."),
  navbarPage("",
             tabPanel("PCA",
                      sidebarLayout(
                        sidebarPanel( width = 3,
                                      HTML("<label style='color:#25b9be; font-weight:bold;'>Select bird species #1:</label>"),
                          selectInput("Species1",
                                      NULL,
                                      choices = analysisSpecies,
                                      selected = "Acorn Woodpecker"),
                          HTML("<label style='color:#e41a1c; font-weight:bold;'>Select bird species #2:</label>"),
                          selectInput("Species2",
                                      NULL,
                                      choices = analysisSpecies,
                                      selected = "Townsend's Solitaire"),
                        ),
                        mainPanel( width = 9,
                          fluidRow(
                            column(width = 4, plotOutput("pcaPlot12")),
                            column(width = 4, plotOutput("pcaPlot34")),
                            column(width = 4, plotOutput("rangeMap"))),
                          fluidRow(
                            column(width = 8,
                                   uiOutput("Species1Volume"),
                                   uiOutput("Species2Volume"),
                                   uiOutput("NicheOverlap")),
                            column(width = 4,
                                   uiOutput("Species1RangeArea"),
                                   uiOutput("Species2RangeArea"),
                                   uiOutput("RangeOverlap"))),
                          h6("LEFT AND CENTER: PCA of habitat niche space, PC1 x PC2 (left) and PC3 x PC4 (center).
         Grey points are individual recording sites. On the PC1 x PC2 plot, text marks the
         mean position of sites in each general landcover type; more detailed landcover
         information is available in the 'about' tab. Filled colors show each species'
         acoustic-use space: the smallest area holding 90% of a kernel density of the
         species' detection rates. Bird detections are based on passive acoustic monitoring
         and identified using BirdNET. Volumes and overlaps are calculated in four dimensions
         (PC1-PC4); the two plots are 2-D views for display. Volumes are in unitless PC units^4.
         RIGHT: Breeding range maps of the two selected species, from eBird Status and Trends.
                             Purple color indicates area of overlap.")
                        )
                      )
             ),
             tabPanel("Boxplot",
                      sidebarLayout(
                        sidebarPanel(
                          selectInput("Birds",
                                      "Select bird species:",
                                      choices = analysisSpecies,
                                      selected = c("Oak Titmouse", "Townsend's Solitaire", "American Robin", "Golden-crowned Kinglet"),
                                      multiple = TRUE),
                          selectInput("SpatVars",
                                      "Select spatial variable:",
                                      choices = spatVarChoices,
                                      selected = "LMA")
                        ),
                        mainPanel(
                          plotOutput("boxPlot"),
                          h6("Boxes show the 25th, 50th and 75th percentiles of the variable across
                             sites, weighted by the species' detection rate at each site.
                             Whiskers show the 5th and 95th percentiles.")
                        ),
                      )),
             tabPanel("Data Download",
                      mainPanel(
                        h5("Acoustic-use Space Volumes"),
                        p("The 4-D volume of each species' acoustic-use space in unitless PCA space, and the number of sites where it was detected."),
                        downloadButton("downloadVolumes", "Download Acoustic-use Space Volumes"),
                        h5("Acoustic-use Space and Range Overlap"),
                        p("The percent acoustic-use space overlap and breeding range overlap of all pairwise species combinations."),
                        downloadButton("downloadNicheOverlaps", "Download Acoustic-use Space and Range Overlap"),
                        h5("Geospatial Metadata"),
                        p("Source details for geospatial layers"),
                        downloadButton("downloadGeospatial", "Download Geospatial Metadata")
                      )
             ),
             tabPanel("About",
                      div(
                        style = "display: flex; flex-wrap: wrap; justify-content: center; gap: 20px; margin-bottom: 20px;",
                        img(src = 'Figure 1.png', width = 800, style = "max-width: 100%; height: auto;"),
                        img(src = 'Figure 2.png', width = 800, style = "max-width: 100%; height: auto;")
                      ),
                      h5("Study sites"),
                      p("AviSpace is based on data from 588 study sites distributed
                      throughout the Sierra Nevada mountain range in California, USA."),
                      h5("Bird data"),
                      p("Bird detection rates are based on acoustic detections at autonomous
                      recording units (ARUs) deployed at each of 588 study sites in 2021-2023,
                      adjusted for day of year and year. Audio data collection efforts were
                      led by Connor Wood and Zach Peery. Red-breasted and Red-naped Sapsucker
                      are combined as one species complex, giving 89 species."),
                      h5("PCA Spatial Variables"),
                      p("The PCA included 91 geospatial variables, summarized within 150 m of each
                      site, describing habitat dimensions including climate, terrain, anthropogenic
                      disturbance, phenology, leaf physiological traits, and ecosystem function.
                      Of 124 variables considered, 28 were removed because they were more than
                      95% correlated with another variable, and 5 were excluded because of data
                      problems. Foliar traits were modeled based on hyperspectral imagery
                      collected in 2018. Trait models were developed primarily by
                      Ethan Shafron and Ting Zheng. The same PCA ordination was used for all bird species."),
                      h5("Acoustic-use Space"),
                      p("Each species' acoustic-use space is the 90% highest-density region of a
                      kernel density estimate on PC1-PC4, weighted by the species' detection rates.
                      Overlap between two species is the shared volume divided by their combined
                      volume (Jaccard overlap)."),
                      h5("Breeding Ranges"),
                      p("Breeding ranges (breeding and resident seasons) are from eBird Status and
                      Trends. Range areas and overlaps are calculated for full breeding ranges in an
                      equal-area projection (EPSG:6933)."),
                      h5("Excluded Sites - Fire"),
                      p("Because bird data (2021-2023) and foliar trait data (2018) were collected in different
                      years, any sites which burned within 150 m between 2018 and the site's last
                      recording day were excluded."),
                      h5("How to cite AviSpace"),
                      p("If you use AviSpace in your published work, please cite"),
                      p("Berman, LM; Schneider, FD; Pavlick, RP; Peery, MZ; Wood, CM;
                        Zheng, T; Shafron, E; Ye, Z; Queally, N; Dean, M; Tagliabue, G;
                        Winiarski, J; Kramer, A; Townsend, P. (in prep)
                        Remote sensing and bioacoustics reveal avian niche partitioning and habitat filtering")
             ),
  )
)


# Server #######################################################################

server <- function(input, output, session) {


  # PCA plots with overlap -----------------------------------------------------
  output$pcaPlot12 <- renderPlot({
    req(input$Species1, input$Species2)
    pca_plot(polygonsPC12, input$Species1, input$Species2, c(1, 2))
  })
  output$pcaPlot34 <- renderPlot({
    req(input$Species1, input$Species2)
    pca_plot(polygonsPC34, input$Species1, input$Species2, c(3, 4))
  })


  # make range maps ------------------------------------------------------------
  output$rangeMap <- renderPlot({
    req(input$Species1, input$Species2)
    range_map(input$Species1, input$Species2)
  })


  # get acoustic-use space volumes and overlap ---------------------------------
  sp1Volume <- reactive({volumes$volume4D[volumes$species == input$Species1]})
  sp2Volume <- reactive({volumes$volume4D[volumes$species == input$Species2]})
  sp12NicheOverlap <- reactive({pair_value(input$Species1, input$Species2, "percentOverlap_4D")})

  output$Species1Volume <- renderUI({HTML(paste0("<span style='color:#25b9be;'>", input$Species1, " Acoustic-use Space: ", round(sp1Volume(),0), " (4-D volume)", "</span>"))})
  output$Species2Volume <- renderUI({HTML(paste0("<span style='color:#e41a1c;'>", input$Species2, " Acoustic-use Space: ", round(sp2Volume(),0), " (4-D volume)", "</span>"))})
  output$NicheOverlap <- renderUI({HTML(paste0("<span style='color:#8849a5;'>", " Acoustic-use Space Overlap: ", round(sp12NicheOverlap(),2), "%", "</span>"))})


  # get range areas ------------------------------------------------------------
  sp1Range <- reactive({rangeAreas$range_area_km2[rangeAreas$species == input$Species1]})
  sp2Range <- reactive({rangeAreas$range_area_km2[rangeAreas$species == input$Species2]})
  sp12RangeOverlap <- reactive({pair_value(input$Species1, input$Species2, "range_percentOverlap")})

  output$Species1RangeArea <- renderUI({HTML(paste0("<span style='color:#25b9be;'>", input$Species1, " Range Area: ", round(sp1Range()/1e6,3), " million km<sup>2</sup>", "</span>"))})
  output$Species2RangeArea <- renderUI({HTML(paste0("<span style='color:#e41a1c;'>", input$Species2, " Range Area: ", round(sp2Range()/1e6,3), " million km<sup>2</sup>", "</span>"))})
  output$RangeOverlap <- renderUI({HTML(paste0("<span style='color:#8849a5;'>", " Range Overlap: ", round(sp12RangeOverlap(),2), "%", "</span>"))})


  # boxplot panel --------------------------------------------------------------
  output$boxPlot <- renderPlot({
    req(input$Birds, input$SpatVars)
    box_plot(input$Birds, input$SpatVars)
  })


  # Data download --------------------------------------------------------------

  # Acoustic-use space volumes
  output$downloadVolumes <- downloadHandler(
    filename = function() {
      paste("AcousticUseSpaceVolumes-", Sys.Date(), ".csv", sep = "")
    },
    content = function(file) {
      write.csv(volumes, file, row.names = FALSE)
    }
  )

  # Acoustic-use space and range overlap
  output$downloadNicheOverlaps <- downloadHandler(
    filename = function() {
      paste("AcousticUseSpaceRangeOverlap-", Sys.Date(), ".csv", sep = "")
    },
    content = function(file) {
      write.csv(nicheRangeOverlap, file, row.names = FALSE)
    }
  )

  # Geospatial Metadata
  output$downloadGeospatial <- downloadHandler(
    filename = function() {
      paste("GeospatialMetadata-", Sys.Date(), ".csv", sep = "")
    },
    content = function(file) {
      write.csv(variableMetadata, file, row.names = FALSE)
    }
  )

}


# Run the app ------------------------------------------------------------------
shinyApp(ui = ui, server = server)
