#MSc figures 
#Oct 20th, 2026

#load packages
library(readr)
library(tidyr)
library(purrr) # for functions and loops (bootstrapping)
library(dplyr) # for general data wrangling
library(lubridate) # for looking at dates
library(janitor) #to clean data frames
library(stringr) #to clean data frames
library(forcats) #to order factors
library(tibble) #for tabulated data



library(glmmTMB) # The swiss army knife of modeling packages
library(DHARMa) # inspect model residuals/check assumptions
library(ggeffects) # for extracting predictions and running post hoc tests
library(broom) # to run nested linear models
library(performance) #to check assumptions of my regressions on normal data
library(insight) #to "fix" performance package
library(lme4)
library(TMB)
library(visreg)
library(fitdistrplus)
library(emmeans)

library(ggplot2) # Plotting data
library(patchwork) # Arrange multiple plots together
library(visreg) # plot model predictions
library(viridisLite) # colour palettes
library(metaDigitise) #to pull data from figures without raw values
library(rphylopic) #to put nice images on our plots
library(patchwork) #to stitch plots together
library(paletteer) #colour palette 

library(ggspatial)
library(sf) #geospatial package for points, lines, and polygons: to map the min distance from an outplant site
library(geosphere) #to map the min distance from an outplant site
library(igraph) #visualization
library(raster) #to map distance via water
library(gdistance) #to map distance via water

#Figure fluff ----
#Fig 3
#using the rphylopic database we will pull an ID for a stock image of a chiton to graph
abalone_uuid <- get_uuid(name = "abalones")
abalone_uuid

#then we will make a small data frame to house the image containing x and y values relevant to our graph of interest so we can add it to our plot
silhouette_df_abalone <- data.frame(
  img_x = 0.07, 
  img_y = "helby_ne", 
  uuid = abalone_uuid)

#Fig 1b)
#using the rphylopic database we will pull an ID for a stock image of a chiton to graph
abalone_uuid_2 <- get_uuid(name = "abalones")
abalone_uuid_2

#then we will make a small data frame to house the image containing x and y values relevant to our graph of interest so we can add it to our plot
silhouette_df_abalone_2 <- data.frame(
  img_x = 0.06, 
  img_y = "execution_rock", 
  uuid = abalone_uuid_2)

#Fig 2
#using the rphylopic database we will pull an ID for a stock image of a chiton to graph
abalone_uuid_3 <- get_uuid(name = "abalones")
abalone_uuid_3

#then we will make a small data frame to house the image containing x and y values relevant to our graph of interest so we can add it to our plot
silhouette_df_abalone_3 <- data.frame(
  img_x = 6, 
  img_y = 0.06, 
  uuid = abalone_uuid_3)


#Fig 1: Map ----
coords <- read.csv("data-processed/coords.csv") #read in processed data from MSc_data script
### Map ----
# Load GREAT shapefile 
hakai_map <- sf::st_read("data-raw/Hakai_coast/COAST_TEST2.shp") %>%
  st_sf() %>%
  st_set_crs(4326)

# honestly not 100% sure what this does
sf_use_s2(FALSE)

# Define colours
blue <- paste("#b9d1df", sep="")

# transform coords into actually map-able coords
coords_clean <- coords %>%
  st_as_sf(coords = c("longitude", "latitude"),
           remove = FALSE) %>%
  st_set_crs(4326)%>%
  mutate(
    site_label = stringr::str_to_title(gsub("_", " ", site)))

###CHECK WHAT SITES ARE CLOSE TO EACHOTHER AND ON THE SAME ASPECT###


# ============================================================
# IDENTIFY POTENTIALLY MATCHING SITES WITHIN 200 METRES
# ACCOUNTING FOR LAND BARRIERS
# ============================================================

# ------------------------------------------------------------
# 1. PROJECT COORDINATES INTO METRES
# ------------------------------------------------------------

# Project site observations
coords_projected <- coords_clean %>%
  st_transform(32610)

# Project coastline / land polygon
hakai_projected <- hakai_map %>%
  st_transform(32610)

# Combine land polygons into one geometry
land_union <- st_union(hakai_projected)


# ------------------------------------------------------------
# 2. IDENTIFY OBSERVATIONS WITHIN 200 METRES
# ------------------------------------------------------------

nearby_sites <- st_is_within_distance(
  coords_projected,
  coords_projected,
  dist = 230 #This is roughly the size of wizard north and also happens to be the size where sites that are named differently start to be included in the same site df 
)

# Create dataframe of unique site pairs
nearby_pairs <- data.frame(
  pair = rep(
    seq_along(nearby_sites),
    lengths(nearby_sites)
  ),
  match = unlist(nearby_sites)
) %>%
  filter(pair < match) %>%
  mutate(
    site_1 = coords_clean$site[pair],
    site_2 = coords_clean$site[match],
    source_1 = coords_clean$source[pair],
    source_2 = coords_clean$source[match]
  )


# ------------------------------------------------------------
# 3. CALCULATE DISTANCE BETWEEN EACH PAIR
# ------------------------------------------------------------

if (nrow(nearby_pairs) > 0) {
  
  nearby_pairs <- nearby_pairs %>%
    mutate(
      distance_m = as.numeric(
        st_distance(
          coords_projected[pair, ],
          coords_projected[match, ],
          by_element = TRUE
        )
      )
    )
  
} else {
  
  nearby_pairs$distance_m <- numeric(0)
  
}


# ------------------------------------------------------------
# 4. CREATE CONNECTING LINES BETWEEN SITE PAIRS
# ------------------------------------------------------------

if (nrow(nearby_pairs) > 0) {
  
  xy <- st_coordinates(coords_projected)
  
  site_lines <- st_sfc(
    lapply(seq_len(nrow(nearby_pairs)), function(i) {
      
      st_linestring(
        rbind(
          xy[nearby_pairs$pair[i], ],
          xy[nearby_pairs$match[i], ]
        )
      )
      
    }),
    crs = st_crs(coords_projected)
  )
  
  
  # ----------------------------------------------------------
  # 5. CALCULATE HOW MUCH LAND EACH LINE CROSSES
  # ----------------------------------------------------------
  
  land_crossing <- vapply(
    seq_along(site_lines),
    function(i) {
      
      intersection <- st_intersection(
        site_lines[i],
        land_union
      )
      
      if (length(intersection) == 0) {
        return(0)
      }
      
      sum(as.numeric(st_length(intersection)))
      
    },
    numeric(1)
  )
  
  
  # ----------------------------------------------------------
  # 6. CLASSIFY SITE PAIRS
  # ----------------------------------------------------------
  
  nearby_pairs <- nearby_pairs %>%
    mutate(
      land_crossing_m = land_crossing,
      
      # Less than 5 m of land crossing = candidate
      # for being on the same side
      same_side = land_crossing_m < 5
    )
  
} else {
  
  nearby_pairs <- nearby_pairs %>%
    mutate(
      land_crossing_m = numeric(0),
      same_side = logical(0)
    )
  
}


# ------------------------------------------------------------
# 7. SEPARATE POTENTIALLY MATCHING AND SEPARATED SITES
# ------------------------------------------------------------

same_side_sites <- nearby_pairs %>%
  filter(same_side == TRUE) %>%
  arrange(distance_m)

opposite_side_sites <- nearby_pairs %>%
  filter(same_side == FALSE) %>%
  arrange(distance_m)


# ------------------------------------------------------------
# 8. VIEW RESULTS
# ------------------------------------------------------------

# Number of nearby pairs
cat("Total pairs within 200 m:", nrow(nearby_pairs), "\n")

# Number of potentially matching pairs
cat("Potentially matching pairs:", nrow(same_side_sites), "\n")

# Number of pairs separated by land
cat("Pairs crossing land:", nrow(opposite_side_sites), "\n")

# View tables
View(same_side_sites)
View(opposite_side_sites)

##moving same source pairs to opposite_side_sites df
# Identify pairs surveyed by the same source
same_source_pairs <- same_side_sites %>%
  filter(source_1 == source_2)

# Remove these pairs from same_side_sites
same_side_sites <- same_side_sites %>%
  filter(
    source_1 != source_2 |
      grepl("wizard_islet_annual", site_1) |
      grepl("wizard_islet_annual", site_2)
  )

# Add them to opposite_side_sites
opposite_side_sites <- bind_rows(
  opposite_side_sites,
  same_source_pairs
) %>%
  arrange(distance_m)

##manually move sites arranged as different to same that have gps locations too close to land such that the code above assesses them as "oppposite" despite having similar aspect and being of different source origins

# Identify sites of problem to manually return to the "same site" df
manual_assessment <- opposite_side_sites %>%
  filter((grepl("taylor_rock", site_1) | grepl("taylor_rock", site_2)) &
      !(grepl("annual", site_1) | grepl("annual", site_2)) &
        (source_1 != source_2) |
  (grepl("prasiola", site_1) | grepl("prasiola", site_2)) &
      !(grepl("second_beach_south", site_1) | grepl("second_beach_south", site_2)) |
    (grepl("swiss", site_1) | grepl("swiss", site_2)) |
    (grepl("ship", site_1) | grepl("ship", site_2)) |
    (grepl("grappler", site_1) | grepl("grappler", site_2)) |
    (grepl("north_helby_rock", site_1) | grepl("north_helby_rock", site_2)) |
    (grepl("ed_king", site_1) | grepl("ed_king", site_2)) &
    (grepl("edward_king_se", site_1) | grepl("edward_king_se", site_2)))

#add these to same site df
same_side_sites <- bind_rows(
  same_side_sites,
  manual_assessment
) %>%
  distinct(pair, match, .keep_all = TRUE) %>%
  arrange(distance_m)

#remove from opposite site df (if that even matters)
opposite_side_sites <- opposite_side_sites %>%
  anti_join(
    manual_assessment %>%
      dplyr::select(pair, match),
    by = c("pair", "match")
  )

# Create a list of all original observations

# Start with every observation in its own group
coords_grouped <- coords_clean %>%
  mutate(
    observation_id = row_number(),
    location_group = observation_id
  )

# Order approved matching pairs by distance
approved_pairs <- same_side_sites %>%
  arrange(distance_m) %>%
  dplyr::select(pair, match, distance_m)

# Process approved pairs from closest to furthest
for (i in seq_len(nrow(approved_pairs))) {
  
  id_1 <- approved_pairs$pair[i]
  id_2 <- approved_pairs$match[i]
  
  # Identify current groups
  group_1 <- coords_grouped$location_group[id_1]
  group_2 <- coords_grouped$location_group[id_2]
  
  if (group_1 == group_2) next
  
  # Get all observations in each group
  members_1 <- coords_grouped %>%
    filter(location_group == group_1)
  
  members_2 <- coords_grouped %>%
    filter(location_group == group_2)
  
  # Check for duplicate sources
  duplicate_sources <- any(
    members_1$source %in% members_2$source
  )
  
  # Check whether BOTH groups belong to Wizard north
  wizard_exception <- all(
    grepl("wizard",
          c(members_1$site, members_2$site),
          ignore.case = TRUE)
  )
  
  # Merge if sources are unique OR both groups are wizard north
  if (!duplicate_sources || wizard_exception) {
    
    coords_grouped$location_group[
      coords_grouped$location_group == group_2
    ] <- group_1
    
  }
}

# Renumber groups consecutively
coords_grouped <- coords_grouped %>%
  mutate(
    location_group = as.integer(
      factor(location_group)
    )
  )

#check and see if this worked
group_check <- coords_grouped %>%
  st_drop_geometry() %>%
  group_by(location_group) %>%
  summarise(
    n_observations = n(),
    n_sources = n_distinct(source),
    sources = paste(sort(unique(source)), collapse = ", "),
    sites = paste(sort(unique(site)), collapse = ", "),
    .groups = "drop"
  )

View(group_check)

#Nov 6th - make code to join all the names of the grouped sites

# ============================================================
# CREATE ONE CONSOLIDATED COORDINATE PER LOCATION GROUP
# ============================================================

# 1. Project coordinates into metres for distance calculations

coords_projected <- coords_grouped %>%
  st_transform(32610)


# 2. Find the most central observed GPS point in each group
#    (spatial medoid = point with the smallest total distance
#     to all other points in its group)

central_sites <- lapply(
  split(seq_len(nrow(coords_projected)),
        coords_projected$location_group),
  function(i) {
    
    group <- coords_projected[i, ]
    
    distances <- units::drop_units(
      st_distance(group)
    )
    
    group[which.min(rowSums(distances)), ]
    
  }
) %>%
  do.call(what = rbind)


# 3. Keep track of which sources and original site names
#    contributed to each consolidated location

site_metadata <- coords_grouped %>%
  st_drop_geometry() %>%
  group_by(location_group) %>%
  summarise(
    n_observations = n(),
    
    sources = paste(
      sort(unique(source)),
      collapse = ", "
    ),
    
    original_site_names = paste(
      sort(unique(site)),
      collapse = ", "
    ),
    
    .groups = "drop"
  )


# 4. Combine central GPS points with group metadata

coords_consolidated <- central_sites %>%
  rename(
    central_point_source = source
  ) %>%
  left_join(
    site_metadata,
    by = "location_group"
  ) %>%
  st_transform(4326)


# 5. Check results

View(coords_consolidated)

# 6. Order sites by nearest neighbour for mapping 

# ============================================================
# ORDER SITES BY NEAREST NEIGHBOUR
# STARTING AT THE SOUTHERNMOST SITE
# ============================================================

# Project coordinates into metres
coords_ordered <- coords_consolidated %>%
  st_transform(32610)

# Extract coordinates
xy <- st_coordinates(coords_ordered)

# Calculate distance between every pair of sites
dist_matrix <- units::drop_units(
  st_distance(coords_ordered)
)

# Identify southernmost site (smallest Y coordinate)
current <- which.min(xy[, "Y"])

# Create vector to store site numbering
site_order <- integer(nrow(coords_ordered))

# Keep track of sites already visited
visited <- rep(FALSE, nrow(coords_ordered))

# Start numbering at southernmost site
for (i in seq_len(nrow(coords_ordered))) {
  
  site_order[current] <- i
  
  visited[current] <- TRUE
  
  # Stop if all sites have been numbered
  if (i == nrow(coords_ordered)) break
  
  # Find the closest unvisited site
  remaining <- which(!visited)
  
  current <- remaining[
    which.min(dist_matrix[current, remaining])
  ]
}

# Add numbering back to original dataset
coords_consolidated <- coords_consolidated %>%
  mutate(site_number = site_order)

#check numbering 
site_lookup <- coords_consolidated %>%
  st_drop_geometry() %>%
  dplyr::select(
    site_number,
    location_group,
    site,
    sources,
    longitude,
    latitude
  ) %>%
  arrange(site_number)

View(site_lookup)

### END ###

## AVERAGE DENSITY MAP ----
#FOR MONDAY FIGURE OUT HOW TO COMBINE THE COORDS_CONSOLIDATED DATASET WITH THE AVERAGE DENSITY SCORE BY A SITE, THEN ADD ALL THOSE DENSITIES TOGETHER TO GET AN AVERAGE. MAP WITH EACH POINT COLOUR SCALED BY GRADIENT OF DENSITY TO SEE IF THAT  IS SIMILAR IN A COLOUR PATTERN TO DISTNACE FROM OUTPLANT SITE
###Nov 7th - add an average density score per the 94 sites on the map

# Create lookup table connecting original names to consolidated names
site_lookup <- coords_consolidated %>%
  dplyr::select(site_label, original_site_names, location_group, outplant, geometry) %>%
  distinct() %>%
  separate_rows(original_site_names, sep = ",\\s*") %>%
  mutate(
    original_site_names = str_trim(original_site_names),
    original_site_names = str_to_lower(original_site_names)
  ) %>%
  distinct(original_site_names, .keep_all = TRUE)

View(site_lookup)
#128 observations because some of them directly named the same thing despite different sources

#just use 2021-2026 data (past 5 years)
Average_density_2020s <- read.csv("data-processed/all_abalone_density.csv") %>%
  filter(year > 2020) %>%
  filter(site != "new_taylor_island_2022", #remove for now while dont have GPS!
         site != "new_flemming_112_2022",
         #site != "tzartus_116",         
         site != "taylor_island_2021", #filter these sites out permanently as replaced in 2022
         site != "flemming_112_2021",
         site != "ed_king_?", #site removed for patchy surveying
         site != "self_point") #remove for now while dont have GPS

#join the abalone data with gps, note there should be 353 entries to match all the density scores in that data file
abalone_density_consolidated_coords <- Average_density_2020s %>%
  mutate(
    site_original = site,
    site_match = str_to_lower(str_trim(site))) %>%
  left_join(site_lookup, by = c("site_match" = "original_site_names")) %>%
  mutate(site = coalesce(site_label, site_original)) %>%
  dplyr::select(-site_match, -site_label)%>%
  st_as_sf()

#View(abalone_density_consolidated_coords)
#they match 353 observations so all data points are accounted for with GPS locations

#Get an average abalone score across data sets for a given site
# CHECK: THIS IS GOING TO BE MORE HEAVILY WEIGHTED BY RLS DATA AND DFO DATA THAN STORMCOAST AND JW DATA
average_abalone_density_site <- abalone_density_consolidated_coords %>%
  group_by(site, outplant) %>%
  summarise(average_density = mean(site_mean_density), #calculate density average across all years of study across all studies
            number_surveys = n(), #tell us how different surveys go into the average
            number_surveyors = n_distinct(source), #tell us how different surveys go into the average
            .groups = "drop")

#Lets see how the two lists compare
setdiff(site_lookup$site_label, average_abalone_density_site$site) #need to test both ways as this is a unidirectional test

setdiff(average_abalone_density_site$site, site_lookup$site_label)
#perfect, no differences detected in the site list. 
#CHECK: We are just missing the updated GPS from JW and DFO

####Weighted average per site: Nov26th, 2026####
#okay so we can't simply do what we did above, we need to take a weighted average

# Combine all survey types within site-year
Site_Year_Density <- abalone_density_consolidated_coords %>%
  group_by(site, year) %>%
  summarise(
    total_area = sum(survey_area_m2, na.rm = TRUE),
    
    site_year_density = sum(
      site_mean_density * survey_area_m2,
      na.rm = TRUE
    ) / total_area,
    
    n_sources = n_distinct(source),
    n_methods = n_distinct(method),
    
    .groups = "drop"
  )

#create a df that weights the density score within each year
Year_Site_Average_Density <- Site_Year_Density %>%
  group_by(site) %>%
  summarise(
    site_mean_density = mean(site_year_density, na.rm = TRUE),
    site_sd_density = sd(site_year_density, na.rm = TRUE),
    number_years = n_distinct(year),
    .groups = "drop")
#this doesn't solve the issue that one year might be the only year generating the average

#Try pooling the averages across all years to dilute this effect?
Overall_Site_Average_Density <- abalone_density_consolidated_coords %>%
  filter(
    !is.na(site_mean_density),
    !is.na(survey_area_m2),
    survey_area_m2 > 0
  ) %>%
  group_by(site) %>%
  summarise(
    outplant = first(outplant),
    total_area_surveyed = sum(survey_area_m2),
    total_abalone_equivalent = sum(
      site_mean_density * survey_area_m2
    ),
    site_mean_density = total_abalone_equivalent /
      total_area_surveyed,
    number_of_years = n_distinct(year),
    number_of_surveys = n(),
    number_of_sources = n_distinct(source),
    .groups = "drop")
#still does not preform super well... I think the main issue we cannot get around is that some sites survey a lot less area and by a less diverse cast of surveyors, whereas others survey a huge amount of area by a very diverse cast. Maybe just provide some filter justification? More than 1 survey done, more than one surveyor, more than a total area of 100m?

Overall_Site_Average_Density_Filtered <- Overall_Site_Average_Density %>%
  filter(number_of_surveys > 1,#not possible to weight the density score for single surveys
         number_of_sources > 1, #diverse survey group (if remove this layer you get 47 observations)
         #this removes all the broken group sites and Baeria by product of just having RLS survey 
         total_area_surveyed > 99) #non-comparable density scores between DFO + SC sites only

#okay lots are close... lets plot them all and then make adjustments from there
# Load GREAT shapefile 
hakai_map <- sf::st_read("data-raw/Hakai_coast/COAST_TEST2.shp") %>%
  st_sf() %>%
  st_set_crs(4326)

# honestly not 100% sure what this does
sf_use_s2(FALSE)

# Define colours
blue <- paste("#b9d1df", sep="")

# Making RLS maps -----
# make a map function
map <- function(lat_min, lat_max, long_min, long_max, 
                coord_data, nh4_var, kelp_var, point_size, map_file, 
                white_background = TRUE, invert = FALSE) {
  
  # invert land and sea colours if I use the potato map
  if(invert == FALSE){
    sea <- blue
    land <- "white"
  }
  if(invert == TRUE){
    sea <- "white"
    land <- blue
  }
  
  # specify black or white background
  if(white_background == TRUE){
    background <- "white"
    features <- "black"
  }
  if(white_background == FALSE){
    background <- "black"
    features <- "white"
  }
  
  ggplot() +
    geom_sf(data = map_file, fill = land, colour = sea) +
    # add points
    geom_sf(data = coord_data,
            alpha = 0.9,
            size = point_size,
            stroke = 2,
            aes(
              fill = {{nh4_var}}, #use this fill later for desnity scores. Also nice to not have big dots over the map as we want to obscure exact site location
              shape = {{kelp_var}},
              colour = {{kelp_var}}))  +
    viridis::scale_fill_viridis(option="magma", direction = -1,
                                guide = guide_colorbar(frame.colour = features, ticks.colour = features)) + #this will be used later to have a continuous colour fill for density scores
    coord_sf(xlim = c(lat_min, lat_max), ylim = c(long_min, long_max), expand = FALSE) + 
    ggrepel::geom_text_repel(data = {{coord_data}},
                             aes(x = longitude, y = latitude, 
                                 label = site_label), nudge_x = 0.001, #get name beside symbol
                             direction = "y",
                             hjust = 0,
                             size = 1,
                             segment.color = NA) +
    labs(fill = "Abalone density", pch = "Outplant site?") + #leave fill for later, for now keep to see map behind obscured data point. pch is for the shape
    scale_shape_manual(
      name = "Outplant site?",
      values = c("yes" = 21, "no" = 21), #star and circle
      breaks = c("yes", "no")
    ) +
    scale_colour_manual(
      values = c("yes" = "#CD64B5FF", "no" = "grey65"),
      breaks = c("yes", "no"),
      guide = "none"
    ) +
    guides(pch = guide_legend(override.aes = 
                                list(colour = c("#CD64B5FF", "grey65")))) +
    # Themes
    theme_bw() +
    theme(
      # panel stuff
      panel.background = element_rect(fill = sea),
      panel.grid.major = element_line(color = sea),
      panel.border = element_rect(fill = NA, colour = features),
      # remove axis
      axis.title = element_blank(),
      axis.text = element_blank(),
      axis.ticks = element_blank(),
      axis.ticks.length = unit(0, "pt"),
      plot.title = NULL,
      plot.margin=grid::unit(c(0,0,0,0), "mm"),
      # Specify legend options
      legend.background = element_rect(color = NA, fill = background),  
      legend.key = element_rect(color = background,  fill = background),  
      legend.key.size = unit(1.2, "lines"),  
      legend.key.height = NULL,  
      legend.key.width = NULL,      
      legend.text = element_text(size = 24, color = features),  
      legend.title = element_text(size = 24, face = "bold", hjust = 0, color = features),  
      legend.position = "right",  
      legend.text.align = NULL,  
      legend.title.align = NULL,  
      legend.direction = "vertical",  
      legend.box = NULL,
      # Specify facetting options
      strip.background = element_rect(fill = "grey30", color = "grey10"),  
      strip.text.x = element_text(size = 30, color = features),  
      strip.text.y = element_text(size = 30, color = features,angle = -90),  
      # Specify plot options
      plot.background = element_rect(color = background, fill = background),  
    ) +
    annotation_scale(location = "br", width_hint = 0.3) +
    annotation_north_arrow(location = "br", which_north = "true", 
                           pad_x = unit(0.0, "in"), pad_y = unit(0.2, "in"),
                           style = north_arrow_fancy_orienteering)
}


## Kieran's minor map revisions
# Legend to the bottom, smaller scale bar, and aligned north arrow
## if you agree, just delete lins 666-762 and it'll flow the same as before

## note- if you end of varying the outplanting site numbers you might need to go with a 3 class system
## note- you've also got some names being double plotting cause they were sampled twice so can switch that easily
# but maybe a version of this map without all site names would be good cause it gets the point across well

## updating
#### Map function ####
map <- function(lat_min, lat_max, long_min, long_max,
                coord_data, nh4_var = NULL, kelp_var, point_size, map_file,
                white_background = TRUE, invert = FALSE) {
  # Invert land and sea colours
  if(invert == FALSE){
    sea <- blue
    land <- "white"
  }
  if(invert == TRUE){
    sea <- "white"
    land <- blue
  }
  # Specify black or white background
  if(white_background == TRUE){
    background <- "white"
    features <- "black"
  }
  if(white_background == FALSE){
    background <- "black"
    features <- "white"
  }
  # Create map
  p <- ggplot() +
    geom_sf(
      data = map_file,
      fill = land,
      colour = sea) +
    # Add points
    # Non-outplant sites (background)
    geom_sf(
      data = coord_data %>% filter(outplant == "no"),
      alpha = 0.9,
      size = point_size,
      stroke = 1,
      aes(
        fill = {{nh4_var}},
        shape = outplant,
        colour = outplant
      )
    ) +
    
    # Outplant sites (add second so they are in foreground)
    geom_sf(
      data = coord_data %>% filter(outplant == "yes"),
      alpha = 1,
      size = point_size, #* 2.5, #make outplant sites larger
      stroke = 1,
      aes(
        fill = {{nh4_var}},
        shape = outplant,
        colour = outplant
      )
    ) +
    viridis::scale_fill_viridis(
      option = "magma",
      direction = -1,
      guide = guide_colorbar(
        frame.colour = features,
        ticks.colour = features)) +
    coord_sf(
      xlim = c(long_min, long_max),
      ylim = c(lat_min, lat_max),
      expand = FALSE) +
    # ggrepel::geom_text_repel(
    #   data = coord_data,
    #   aes(
    #     x = longitude,
    #     y = latitude
    #     label = site_number),
      # nudge_x = 0.001,
      # direction = "y",
      # hjust = 0,
      # size = 1.5,
      # box.padding = 0.15,
      # point.padding = 0.1,
      # max.overlaps = 5,
      # max.iter = 5000,
      # segment.colour = NA,
      # seed = 123 ) +
      #segment.color = NA) +
    labs(
      fill = "Abalone density",
      shape = "Outplant") +
    scale_shape_manual(
      name = "Outplant",
      values = c(
        "yes" = 23,
        "no" = 21),
      breaks = c("yes", "no")) +
    scale_colour_manual(
      values = c(
        "yes" = "#CD64B5FF",
        "no" = "grey65"),
      breaks = c("yes", "no"),
      guide = "none") +
    guides(
      shape = guide_legend(
        title.position = "left",
        title.hjust = 0.5,
        direction = "horizontal",
        nrow = 1,
        position = "bottom",
        override.aes = list(
          colour = c("#CD64B5FF", "grey65"),
          fill = c("white", "white"),
          alpha = 1,
          size = 3,
          stroke = 1
        )
      ),
      fill = guide_colorbar(
        frame.colour = features,
        ticks.colour = features,
        position = "right"
      )
    ) +
    # Themes
    theme_bw() +
    theme(
      panel.background = element_rect(fill = sea),
      panel.grid.major = element_line(color = sea),
      panel.border = element_rect(fill = NA, colour = features),
      axis.title = element_blank(),
      axis.text = element_blank(),
      axis.ticks = element_blank(),
      axis.ticks.length = grid::unit(0, "pt"),
      plot.margin = grid::unit(c(0, 0, 0, 0), "mm"),
      legend.background = element_rect(color = NA, fill = background),
      legend.key = element_rect(color = background, fill = background),
      legend.key.size = grid::unit(1.2, "lines"),
      legend.text = element_text(size = 8, color = features),
      legend.title = element_text(size = 24, face = "bold", color = features),
      legend.position = "right",
      legend.direction = "vertical",
      legend.box = "horizontal",
      strip.background = element_rect(fill = "grey30", color = "grey10"),
      strip.text.x = element_text(size = 30, color = features),
      strip.text.y = element_text(size = 30, color = features, angle = -90),
      plot.background = element_rect(color = background, fill = background)) +
    # Scale bar - bottom right
    annotation_scale(
      location = "br",
      width_hint = 0.2,
      pad_x = grid::unit(0.1, "in"),
      pad_y = grid::unit(0.05, "in")) +
    # North arrow - bottom right
    annotation_north_arrow(
      location = "br",
      which_north = "true",
      pad_x = grid::unit(0.01, "in"),
      pad_y = grid::unit(0.15, "in"),
      style = north_arrow_fancy_orienteering)
  return(p)
}

#chat fix map
# Create map
map <- function(lat_min, lat_max, long_min, long_max,
                coord_data, nh4_var = NULL, kelp_var, point_size, map_file,
                white_background = TRUE, invert = FALSE) {
  
  # Invert land and sea colours
  if(invert == FALSE){
    sea <- blue
    land <- "white"
  }
  
  if(invert == TRUE){
    sea <- "white"
    land <- blue
  }
  
  # Specify black or white background
  if(white_background == TRUE){
    background <- "white"
    features <- "black"
  }
  
  if(white_background == FALSE){
    background <- "black"
    features <- "white"
  }
  
  # Create map
  p <- ggplot() +
    
    # Add land
    geom_sf(
      data = map_file,
      fill = land,
      colour = sea
    ) +
    
    # Non-outplant sites (background)
    geom_sf(
      data = coord_data %>% filter(outplant == "no"),
      alpha = 0.9,
      size = point_size,
      stroke = 1,
      show.legend = c(
        fill = TRUE,
        shape = FALSE,
        colour = FALSE
      ),
      aes(
        fill = {{nh4_var}},
        shape = outplant,
        colour = outplant
      )
    ) +
    
    # Outplant sites (foreground)
    geom_sf(
      data = coord_data %>% filter(outplant == "yes"),
      alpha = 1,
      size = point_size,
      stroke = 1,
      show.legend = c(
        fill = TRUE,
        shape = FALSE,
        colour = FALSE
      ),
      aes(
        fill = {{nh4_var}},
        shape = outplant,
        colour = outplant
      )
    ) +
    
    # Separate legend-only points
    geom_point(
      data = data.frame(
        x = c(long_min - 1, long_min - 1),
        y = c(lat_min - 1, lat_min - 1),
        outplant = factor(
          c("yes", "no"),
          levels = c("yes", "no")
        )
      ),
      aes(
        x = x,
        y = y,
        shape = outplant,
        colour = outplant
      ),
      inherit.aes = FALSE,
      fill = NA,
      size = 3,
      stroke = 1,
      show.legend = TRUE
    ) +
    
    # Abalone density scale
    viridis::scale_fill_viridis(
      option = "mako",
      direction = -1
    ) +
    
    # Map boundaries
    coord_sf(
      xlim = c(long_min, long_max),
      ylim = c(lat_min, lat_max),
      expand = FALSE
    ) +
    
    # Legend labels
    labs(
      fill = expression("Abalone density (" * m^-2 * ")"),
      shape = "Outplant status"
    ) +
    
    # Outplant shapes
    scale_shape_manual(
      name = "Outplant status",
      values = c(
        "yes" = 23,
        "no" = 21
      ),
      breaks = c("yes", "no"),
      labels = c("Yes", "No"),
      drop = FALSE
    ) +
    
    # Outplant outline colours
    scale_colour_manual(
      values = c(
        "yes" = "#CD64B5FF",
        "no" = "grey65"
      ),
      breaks = c("yes", "no"),
      guide = "none"
    ) +
    
    # Legend positioning and appearance
    guides(
      shape = guide_legend(
        title.position = "top",
        title.hjust = 0.5,
        label.position = "right",
        direction = "horizontal",
        nrow = 1,
        order = 2,
        override.aes = list(
          colour = c("#CD64B5FF", "grey65"),
          fill = NA,
          shape = c(23, 21),
          alpha = 1,
          size = 3,
          stroke = 1
        )
      ),
      
      fill = guide_colorbar(
        title.position = "top",
        title.hjust = 0.5,
        direction = "horizontal",
        barwidth = grid::unit(8, "cm"),
        barheight = grid::unit(0.5, "cm"),
        frame.colour = features,
        ticks.colour = features,
        order = 1
      )
    ) +
    
    # Themes
    theme_bw() +
    theme(
      panel.background = element_rect(fill = sea),
      panel.grid.major = element_line(color = sea),
      panel.border = element_rect(fill = NA, colour = features),
      axis.title = element_blank(),
      axis.text = element_blank(),
      axis.ticks = element_blank(),
      axis.ticks.length = grid::unit(0, "pt"),
      plot.margin = grid::unit(c(0, 0, 0, 0), "mm"),
      
      legend.background = element_rect(
        color = NA,
        fill = background
      ),
      
      legend.key = element_rect(
        color = background,
        fill = background
      ),
      
      legend.key.size = grid::unit(1.2, "lines"),
      
      legend.text = element_text(
        size = 8,
        color = features
      ),
      
      legend.title = element_text(
        size = 24,
        color = features
      ),
      
      legend.position = "right",
      legend.direction = "vertical",
      legend.box = "vertical",
      legend.box.just = "center",
      legend.justification = "center",
      
      strip.background = element_rect(
        fill = "grey30",
        color = "grey10"
      ),
      
      strip.text.x = element_text(
        size = 30,
        color = features
      ),
      
      strip.text.y = element_text(
        size = 30,
        color = features,
        angle = -90
      ),
      
      plot.background = element_rect(
        color = background,
        fill = background
      )
    ) +
    
    # Scale bar - bottom right
    annotation_scale(
      location = "br",
      width_hint = 0.2,
      pad_x = grid::unit(0.1, "in"),
      pad_y = grid::unit(0.05, "in")
    ) +
    
    # North arrow - bottom right
    annotation_north_arrow(
      location = "br",
      which_north = "true",
      pad_x = grid::unit(0.01, "in"),
      pad_y = grid::unit(0.15, "in"),
      style = north_arrow_fancy_orienteering
    )
  
  return(p)
}

#### Make a map (weighted average no filter)####
Map_Figure <- map(
  lat_min = 48.73,
  lat_max = 49.00,
  long_min = -125.4,
  long_max = -124.99,
  coord_data = Overall_Site_Average_Density,
  nh4_var = site_mean_density,
  point_size = 3,
  kelp_var = outplant,
  map_file = hakai_map)
Map_Figure

#### Export map at 1200 DPI ####
ggsave(
  filename = "figures/MSc/2021-2026_Abalone_Density_Map.png",
  plot = Map_Figure,
  width = 20,
  height = 18,
  units = "cm",
  dpi = 1200,
  bg = "white")
##

#### Make a map (weighted average with filter)####
Map_Figure_Filtered <- map(
  lat_min = 48.79,
  lat_max = 48.96,
  long_min = -125.26,
  long_max = -125,
  coord_data = Overall_Site_Average_Density_Filtered,
  nh4_var = site_mean_density,
  point_size = 3,
  kelp_var = outplant,
  map_file = hakai_map)
Map_Figure_Filtered
#again, this seems to be inflated on the factor of if there were few survey groups and if SC surveyed the site

#### Export map at 1200 DPI ####
ggsave(
  filename = "figures/MSc/2021-2026_Abalone_Density_Map_Filtered.png",
  plot = Map_Figure_Filtered,
  width = 20,
  height = 18,
  units = "cm",
  dpi = 1200,
  bg = "white")
##


#rewrite map function with labels for insets
map_label <- function(lat_min, lat_max, long_min, long_max,
                coord_data, nh4_var = NULL, kelp_var, point_size, map_file,
                white_background = TRUE, invert = FALSE) {
  # Invert land and sea colours
  if(invert == FALSE){
    sea <- blue
    land <- "white"
  }
  if(invert == TRUE){
    sea <- "white"
    land <- blue
  }
  # Specify black or white background
  if(white_background == TRUE){
    background <- "white"
    features <- "black"
  }
  if(white_background == FALSE){
    background <- "black"
    features <- "white"
  }
  coord_data <- coord_data %>%
    mutate(
      observation_group = case_when(
        number_surveyors == 1 ~ "1",
        number_surveyors == 2 ~ "2",
        number_surveyors == 3 ~ "3",
        number_surveyors == 4 ~ "4",
        number_surveyors == 5 ~ "5",
      )
    )
  # Create map
  p <- ggplot() +
    geom_sf(
      data = map_file,
      fill = land,
      colour = sea) +
    # Add points
    # Non-outplant sites (background)
    geom_sf(
      data = coord_data %>% filter(outplant == "no"),
      alpha = 0.9,
      #size = point_size,
      stroke = 2,
      aes(
        fill = {{nh4_var}},
        shape = observation_group,
        colour = {{kelp_var}},
        size = number_surveyors
      )
    ) +
    
    # Outplant sites (add second so they are in foreground)
    geom_sf(
      data = coord_data %>% filter(outplant == "yes"),
      alpha = 1,
      #size = point_size * 2.5, #make outplant sites larger
      stroke = 2,
      aes(
        fill = {{nh4_var}},
        shape = observation_group,
        colour = {{kelp_var}},
        size = number_surveyors
      )
    ) +
    viridis::scale_fill_viridis(
      option = "magma",
      direction = -1,
      guide = guide_colorbar(
        frame.colour = features,
        ticks.colour = features)) +
    scale_size_continuous(
      name = "Number of observations",
      range = c(1, 5)
    ) +
    scale_shape_manual(
      name = "Number of observations",
      values = c(
        "1" = 21, #these shapes can take colour and fill! others cant
        "2" = 22,
        "3" = 23,
        "4" = 24,
        "5" = 25
      )
    ) +
    coord_sf(
      xlim = c(long_min, long_max),
      ylim = c(lat_min, lat_max),
      expand = FALSE) +
    # ggrepel::geom_text_repel(
    #   data = coord_data  %>%
    #     filter(
    #       longitude >= long_min,
    #       longitude <= long_max,
    #       latitude >= lat_min,
    #       latitude <= lat_max
    #     ),
    #   aes(
    #     x = longitude,
    #     y = latitude,
    #     label = site_label),
    # nudge_x = 0.001,
    # direction = "y",
    # hjust = 0,
    # size = 1.5,
    # box.padding = 0.15,
    # point.padding = 0.1,
    # max.overlaps = 5,
    # max.iter = 5000,
    # segment.colour = NA,
    # xlim = c(long_min, long_max),
    # ylim = c(lat_min, lat_max),
    # seed = 123 ) +
    labs(
      fill = "Abalone density",
      shape = "Outplant") +
    # #scale_shape_manual(
    #   name = "Outplant",
    #   values = c(
    #     "yes" = 21,
    #     "no" = 21),
    #   breaks = c("yes", "no")) +
    scale_colour_manual(
      values = c(
        "yes" = "#CD64B5FF",
        "no" = "grey65"),
      breaks = c("yes", "no"),
      guide = "none") +
    #guides(
      # shape = guide_legend(
      #   title.position = "left",
      #   title.hjust = 0.5,
      #   direction = "horizontal",
      #   nrow = 1,
      #   override.aes = list(
      #     colour = c("#CD64B5FF", "grey65")))) +
    # Themes
    theme_bw() +
    theme(
      panel.background = element_rect(fill = sea),
      panel.grid.major = element_line(color = sea),
      panel.border = element_rect(fill = NA, colour = features),
      axis.title = element_blank(),
      axis.text = element_blank(),
      axis.ticks = element_blank(),
      axis.ticks.length = grid::unit(0, "pt"),
      plot.margin = grid::unit(c(0, 0, 0, 0), "mm"),
      legend.background = element_rect(color = NA, fill = background),
      legend.key = element_rect(color = background, fill = background),
      legend.key.size = grid::unit(1.2, "lines"),
      legend.text = element_text(size = 24, color = features),
      legend.title = element_text(size = 24, face = "bold", color = features),
      legend.position = "bottom",
      legend.direction = "horizontal",
      legend.box = "horizontal",
      strip.background = element_rect(fill = "grey30", color = "grey10"),
      strip.text.x = element_text(size = 30, color = features),
      strip.text.y = element_text(size = 30, color = features, angle = -90),
      plot.background = element_rect(color = background, fill = background)) +
    # Scale bar - bottom left
    annotation_scale(
      location = "br",
      width_hint = 0.2,
      pad_x = grid::unit(0.1, "in"),
      pad_y = grid::unit(0.05, "in")) +
    # North arrow - top left
    annotation_north_arrow(
      location = "br",
      which_north = "true",
      pad_x = grid::unit(0.01, "in"),
      pad_y = grid::unit(0.15, "in"),
      style = north_arrow_fancy_orienteering)
  return(p)
}

#SW Deer Group#
SWDEER_Map_Figure <- map_label(
  lat_min = 48.79,
  lat_max = 48.86,
  long_min = -125.26,
  long_max = -125.13,
  coord_data = average_abalone_density_site,
  nh4_var = average_density,
  point_size = 0.5,
  kelp_var = outplant,
  map_file = hakai_map) 
SWDEER_Map_Figure

#NE Deer Group#
NEDEER_Map_Figure <- map_label(
  lat_min = 48.8325, #flip these from SW so top = bottom (but add enough to see outplant sites?)
  lat_max = 48.96, 
  long_min = -125.18,
  long_max = -125,
  coord_data = average_abalone_density_site,
  nh4_var = average_density,
  point_size = 0.5,
  kelp_var = outplant,
  map_file = hakai_map)
NEDEER_Map_Figure

#Maps filtered for >1 surveyors#
average_abalone_density_site_over1 <- average_abalone_density_site %>%
  filter(number_surveyors >1)

#south
subset_SWDEER_Map_Figure <- map_label(
  lat_min = 48.79,
  lat_max = 48.86,
  long_min = -125.26,
  long_max = -125.13,
  coord_data = average_abalone_density_site_over1,
  nh4_var = average_density,
  point_size = 0.5,
  kelp_var = outplant,
  map_file = hakai_map) 
subset_SWDEER_Map_Figure

#north
subset_NEDEER_Map_Figure <- map_label(
  lat_min = 48.8325, #flip these from SW so top = bottom (but add enough to see outplant sites?)
  lat_max = 48.96, 
  long_min = -125.18,
  long_max = -125,
  coord_data = average_abalone_density_site_over1,
  nh4_var = average_density,
  point_size = 0.5,
  kelp_var = outplant,
  map_file = hakai_map)
subset_NEDEER_Map_Figure

#all deer group (all other sites removed)
subset_Map_Figure <- map_label(
  lat_min = 48.79,
  lat_max = 48.96,
  long_min = -125.26,
  long_max = -125,
  coord_data = average_abalone_density_site_over1,
  nh4_var = average_density,
  point_size = 0.5,
  kelp_var = outplant,
  map_file = hakai_map)
subset_Map_Figure

## testing the idea of a distance out outplanting grid 
## i'm not sure how you already determined distance to outplanting so don't let this superceed that
## but if you think it's useful then this approach could be revised

library(sf)
library(dplyr)
library(ggplot2)
library(ggrepel)
library(ggspatial)

#### 1. Prepare spatial data ####
# UTM Zone 10N for distance calculations in metres
sites <- st_transform(coords_clean, 26910)
land <- st_transform(hakai_map, 26910)
outplants <- sites %>% filter(outplant == "yes")

#### 2. Distance from each site to nearest outplant ####
nearest_site <- st_nearest_feature(sites, outplants)
sites$distance_km <- as.numeric(
  st_distance(sites, outplants[nearest_site, ], by_element = TRUE)
) / 1000

#### 3. Create a 250 m grid across the map ####
map_extent <- st_as_sfc(st_bbox(c(
  xmin = -125.4, xmax = -124.99,
  ymin = 48.73, ymax = 49.00
), crs = st_crs(4326))) %>% st_transform(26910)

grid <- st_sf(geometry = st_make_grid(map_extent, cellsize = 100))
grid_centres <- st_centroid(grid)

#### 4. Calculate distance for each grid cell ####
nearest_grid <- st_nearest_feature(grid_centres, outplants)
grid$distance_km <- as.numeric(
  st_distance(grid_centres, outplants[nearest_grid, ], by_element = TRUE)
) / 1000

#### 5. Prepare site labels ####
sites_ll <- st_transform(sites, 4326)
site_labels <- cbind(st_drop_geometry(sites_ll), st_coordinates(sites_ll))

#### 6. Plot distance grid, land, and all sites ####
Distance_Map <- ggplot() +
  # Distance surface
  geom_sf(
    data = grid,
    aes(fill = distance_km),
    colour = NA,
    linewidth = 0) +
  scale_fill_viridis_c(
    option = "mako",
    direction = -1,
    name = "Distance to nearest\noutplant (km)") +
  # Land overlay
  geom_sf(
    data = land,
    fill = "white",
    colour = "grey55",
    linewidth = 0.15) +
  # Plot all monitoring sites
  geom_sf(
    data = sites,
    aes(colour = outplant),
    size = 2.5,
    alpha = 0.9) +
  scale_colour_manual(
    values = c("yes" = "#CD64B5FF", "no" = "grey65"),
    name = "Outplant",
    breaks = c("yes", "no")) +
  coord_sf(
    crs = st_crs(4326),
    default_crs = st_crs(4326),
    xlim = c(-125.4, -124.99),
    ylim = c(48.73, 49.00),
    expand = FALSE) +
  labs(x = NULL, y = NULL) +
  theme_bw() +
  theme(
    panel.background = element_rect(fill = "white"),
    panel.grid = element_blank(),
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    legend.position = "bottom",
    legend.title = element_text(size = 11, face = "bold"),
    legend.text = element_text(size = 10),
    plot.margin = margin(5, 5, 5, 5, "mm"))
Distance_Map

#### 7. Export at 600 DPI ####
ggsave(
  filename = "figures/MSc/Distance_To_Nearest_Outplant.png",
  plot = Distance_Map,
  width = 20,
  height = 18,
  units = "cm",
  dpi = 600,
  bg = "white")

### test end

## lets see if we can do this with closest site via water now

#### 1. Transform data to UTM Zone 10N ####

sites <- st_transform(average_abalone_density_site, 26910) %>%
  st_cast("POINT")
land <- st_transform(hakai_map, 26910)

#extract site coordinates
table(st_geometry_type(sites))

outplants <- sites %>%
  filter(outplant == "yes")

#### 2. Create a 100 m raster covering the map ####

map_extent <- st_as_sfc(st_bbox(c(
  xmin = -125.4,
  xmax = -124.99,
  ymin = 48.73,
  ymax = 49.00
), crs = st_crs(4326))) %>%
  st_transform(26910)

bb <- st_bbox(map_extent)

water_raster <- raster(
  xmn = bb["xmin"],
  xmx = bb["xmax"],
  ymn = bb["ymin"],
  ymx = bb["ymax"],
  resolution = 100,
  crs = "EPSG:26910"
)

#### 3. Identify land and water cells ####

# Rasterize land polygons
land_raster <- rasterize(
  as(land, "Spatial"),
  water_raster,
  field = 1,
  background = NA
)

# Start with all cells classified as water
water_raster[] <- 1

# Land cells are made impassable (NA)
water_raster[!is.na(land_raster[])] <- NA

#### 4. Create water-only movement network ####

# Use 4-direction movement to prevent diagonal corner-cutting
water_transition <- transition(
  water_raster,
  transitionFunction = function(x) 1,
  directions = 4
)

# Correct for distances between cells
water_transition <- geoCorrection(
  water_transition,
  type = "c",
  multpl = FALSE
)

#### 5. Create coordinates for all water cells ####

water_cells <- which(!is.na(water_raster[]))

water_cell_coordinates <- xyFromCell(
  water_raster,
  water_cells
)

#### 6. Snap outplant locations to nearest water cells ####

outplant_coordinates_original <- st_coordinates(outplants)

outplant_coordinates_snapped <- outplant_coordinates_original

for(i in seq_len(nrow(outplant_coordinates_original))) {
  
  nearest_water <- which.min(
    sqrt(
      (water_cell_coordinates[, 1] -
         outplant_coordinates_original[i, 1])^2 +
        (water_cell_coordinates[, 2] -
           outplant_coordinates_original[i, 2])^2
    )
  )
  
  outplant_coordinates_snapped[i, ] <-
    water_cell_coordinates[nearest_water, ]
}

# Calculate how far each outplant was snapped
outplant_snap_distance_m <- sqrt(
  rowSums(
    (outplant_coordinates_original -
       outplant_coordinates_snapped)^2
  )
)

outplants$snap_distance_m <- outplant_snap_distance_m

#### 7. Calculate water-route distance from each outplant ####

distance_surfaces <- lapply(
  seq_len(nrow(outplants)),
  function(i) {
    
    accCost(
      water_transition,
      outplant_coordinates_snapped[i, , drop = FALSE]
    )
  }
)

# Explicitly assign CRS to each distance surface
distance_surfaces <- lapply(
  distance_surfaces,
  function(r) {
    crs(r) <- crs(water_raster)
    r
  }
)

#### 8. Find the shortest water route to ANY outplant ####

distance_stack <- stack(distance_surfaces)

water_distance_raster <- calc(
  distance_stack,
  fun = function(x) {
    if(all(is.na(x))) {
      NA_real_
    } else {
      min(x, na.rm = TRUE)
    }
  }
)

# Explicitly preserve CRS
crs(water_distance_raster) <- crs(water_raster)

#### 9. Snap monitoring sites to nearest water cells ####

site_coordinates_original <- st_coordinates(sites)

#these should return 90 (or the number of sites in the sites df)
nrow(sites)
nrow(site_coordinates_original)

site_coordinates_snapped <- site_coordinates_original

for(i in seq_len(nrow(site_coordinates_original))) {
  
  nearest_water <- which.min(
    sqrt(
      (water_cell_coordinates[, 1] -
         site_coordinates_original[i, 1])^2 +
        (water_cell_coordinates[, 2] -
           site_coordinates_original[i, 2])^2
    )
  )
  
  site_coordinates_snapped[i, ] <-
    water_cell_coordinates[nearest_water, ]
}

# Calculate distance monitoring sites were snapped
sites$snap_distance_m <- sqrt(
  rowSums(
    (site_coordinates_original -
       site_coordinates_snapped)^2
  )
)

#### 10. Extract water-route distances at monitoring sites ####

sites$distance_km <- extract(
  water_distance_raster,
  site_coordinates_snapped
) / 1000

#### 11. Reproject distance raster for plotting ####

water_distance_raster_ll <- projectRaster(
  water_distance_raster,
  crs = CRS("+proj=longlat +datum=WGS84 +no_defs"),
  method = "ngb"
)

#### 12. Convert distance raster to dataframe ####

names(water_distance_raster_ll) <- "distance_km"

distance_grid <- rasterToPoints(
  water_distance_raster_ll,
  spatial = FALSE
) %>%
  as.data.frame() %>%
  rename(
    longitude = x,
    latitude = y
  ) %>%
  filter(!is.na(distance_km))

#### 13. Check snapping distances ####

# Outplants
outplants %>%
  st_drop_geometry() %>%
  dplyr::select(site, snap_distance_m) %>%
  arrange(desc(snap_distance_m))

# Monitoring sites
sites %>%
  st_drop_geometry() %>%
  dplyr::select(site, outplant, snap_distance_m, distance_km) %>%
  arrange(desc(snap_distance_m))

# Summary of snapping distances
summary(sites$snap_distance_m)
summary(outplants$snap_distance_m)

#to graph
#convert water distance to sf
grid_water <- st_as_sf(
  distance_grid,
  coords = c("longitude", "latitude"),
  crs = 4326
) %>%
  st_transform(26910)

# Define your original map extent in longitude/latitude
map_extent <- st_as_sfc(
  st_bbox(
    c(
      xmin = -125.4,
      xmax = -124.99,
      ymin = 48.73,
      ymax = 49.00
    ),
    crs = st_crs(4326)
  )
) %>%
  st_transform(26910)

# Extract projected map limits
map_bounds <- st_bbox(map_extent)

# Convert the original projected water-distance raster to a dataframe
water_distance_points <- raster::rasterToPoints(
  water_distance_raster,
  spatial = FALSE
) %>%
  as.data.frame()

# Rename raster columns
names(water_distance_points) <- c("x", "y", "distance_m")

# Convert distance from metres to kilometres
water_distance_points <- water_distance_points %>%
  mutate(distance_km = distance_m / 1000)


Distance_Map_Water <- ggplot() +
  
  # Water-distance surface
  geom_raster(
    data = water_distance_points,
    aes(
      x = x,
      y = y,
      fill = distance_km
    )
  ) +
  
  scale_fill_viridis_c(
    option = "mako",
    direction = -1,
    name = "Water distance to\nnearest outplant (km)"
  ) +
  
  # Land overlay
  geom_sf(
    data = land,
    fill = "white",
    colour = "grey55",
    linewidth = 0.15
  ) +
  
  # Monitoring sites
  geom_sf(
    data = sites,
    aes(colour = outplant),
    size = 2.5,
    alpha = 0.9
  ) +
  
  scale_colour_manual(
    values = c(
      "yes" = "#CD64B5FF",
      "no" = "grey65"
    ),
    name = "Outplant",
    breaks = c("yes", "no"),
    labels = c("Yes", "No")
  ) +
  
  coord_sf(
    crs = st_crs(26910),
    default_crs = st_crs(26910),
    xlim = c(map_bounds["xmin"], map_bounds["xmax"]),
    ylim = c(map_bounds["ymin"], map_bounds["ymax"]),
    expand = FALSE
  ) +
  
  labs(
    x = NULL,
    y = NULL
  ) +
  
  theme_bw() +
  
  theme(
    panel.background = element_rect(fill = "white"),
    panel.grid = element_blank(),
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    legend.position = "bottom",
    legend.title = element_text(size = 11, face = "bold"),
    legend.text = element_text(size = 10),
    plot.margin = margin(5, 5, 5, 5, "mm")
  )

Distance_Map_Water



## AVERAGE DENSITY MAP ----
#FOR MONDAY FIGURE OUT HOW TO COMBINE THE COORDS_CONSOLIDATED DATASET WITH THE AVERAGE DENSITY SCORE BY A SITE, THEN ADD ALL THOSE DENSITIES TOGETHER TO GET AN AVERAGE. MAP WITH EACH POINT COLOUR SCALED BY GRADIENT OF DENSITY TO SEE IF THAT  IS SIMILAR IN A COLOUR PATTERN TO DISTNACE FROM OUTPLANT SITE
###Nov 7th - add an average density score per the 94 sites on the map

# Create lookup table connecting original names to consolidated names
site_lookup <- coords_consolidated %>%
  dplyr::select(site_label, original_site_names, location_group, outplant, geometry) %>%
  distinct() %>%
  separate_rows(original_site_names, sep = ",\\s*") %>%
  mutate(
    original_site_names = str_trim(original_site_names),
    original_site_names = str_to_lower(original_site_names)
  ) %>%
  distinct(original_site_names, .keep_all = TRUE)

View(site_lookup)
#128 observations because some of them directly named the same thing despite different sources

#just use 2021-2026 data (past 5 years)
Average_density_2020s <- read.csv("data-processed/all_abalone_density.csv") %>%
  filter(year > 2020) %>%
  filter(site != "new_taylor_island_2022", #remove for now while dont have GPS!
         site != "new_flemming_112_2022",
         site != "tzartus_116",        #filter these sites out permanently as replaced in 2022 
         site != "taylor_island_2021",
         site != "flemming_112_2021",
         site != "ed_king_?", #site removed for patchy surveying
         site != "self_point") #remove for now while dont have GPS

#join the abalone data, note there should be 345 entries to match all the density scores in that data file
abalone_density_consolidated_coords <- Average_density_2020s %>%
  mutate(
    site_original = site,
    site_match = str_to_lower(str_trim(site))
  ) %>%
  left_join(
    site_lookup,
    by = c("site_match" = "original_site_names")
  ) %>%
  mutate(
    site = coalesce(site_label, site_original)
  ) %>%
  dplyr::select(-site_match, -site_label)%>%
  st_as_sf()

#View(abalone_density_consolidated_coords)
#they match 345 observations so all data points are accounted for with GPS locations

#Get an average abalone score across data sets for a given site
# CHECK: THIS IS GOING TO BE MORE HEAVILY WEIGHTED BY RLS DATA AND DFO DATA THAN STORMCOAST AND JW DATA
average_abalone_density_site <- abalone_density_consolidated_coords %>%
  group_by(site, outplant) %>%
  summarise(average_density = mean(site_mean_density), #calculate density average across all years of study across all studies
            number_surveys = n(), #tell us how different surveys go into the average
            number_surveyors = n_distinct(source), #tell us how different surveys go into the average
            .groups = "drop")

####Weighted average per site: Nov26th, 2026####
#okay so we can't simply do what we did above, we need to take a weighted average

# Combine all survey types within site-year
Site_Year_Density <- abalone_density_consolidated_coords %>%
  group_by(site, year) %>%
  summarise(
    total_area = sum(survey_area_m2, na.rm = TRUE),
    
    site_year_density = sum(
      site_mean_density * survey_area_m2,
      na.rm = TRUE
    ) / total_area,
    
    n_sources = n_distinct(source),
    n_methods = n_distinct(method),
    
    .groups = "drop"
  )

#create a df that weights the density score within each year
Year_Site_Average_Density <- Site_Year_Density %>%
  group_by(site) %>%
  summarise(
    site_mean_density = mean(site_year_density, na.rm = TRUE),
    site_sd_density = sd(site_year_density, na.rm = TRUE),
    number_years = n_distinct(year),
    .groups = "drop")
#this doesn't solve the issue that one year might be the only year generating the average

#Try pooling the averages across all years to dilute this effect?
Overall_Site_Average_Density <- abalone_density_consolidated_coords %>%
  filter(
    !is.na(site_mean_density),
    !is.na(survey_area_m2),
    survey_area_m2 > 0
  ) %>%
  group_by(site) %>%
  summarise(
    total_area_surveyed = sum(survey_area_m2),
    total_abalone_equivalent = sum(
      site_mean_density * survey_area_m2
    ),
    site_mean_density = total_abalone_equivalent /
      total_area_surveyed,
    number_of_years = n_distinct(year),
    number_of_surveys = n(),
    number_of_sources = n_distinct(source),
    .groups = "drop")
#still does not preform super well... I think the main issue we cannot get around is that some sites survey a lot less area and by a less diverse cast of surveyors, whereas others survey a huge amount of area by a very diverse cast. Maybe just provide some filter justification? More than 1 survey done, more than one surveyor, more than a total area of 100m?

Overall_Site_Average_Density_Filtered <- Overall_Site_Average_Density %>%
  filter(number_of_surveys > 1,#not possible to weight the density score for single surveys
         number_of_sources > 1, #diverse survey group (if remove this layer you get 47 observations)
         total_area_surveyed > 99) #non-comparable density scores between DFO + SC sites only

#Fig 3: JW rate ----

#first make df have site level outplant information
rate <- read.csv("data-processed/all_abalone_density.csv") %>%
  mutate(outplant = case_when(str_detect(site, "scotts_bay") ~"yes", #add a column for outplant level
                              str_detect(site, "aguilar_point") ~"yes",
                              str_detect(site, "grappler") ~"yes",
                              str_detect(site, "taylor_ed_king") ~"yes",
                              str_detect(site, "sandford_sw") ~"yes",
                              str_detect(site, "helby_sw") ~"yes",
                              TRUE ~ "no")) %>% #everything else = not outplant
  mutate(site = case_when(str_detect(site, "_se") ~ str_replace(site, "_se", "_southeast"), #rename sites that are just directions to their full name
                          str_detect(site, "_ne") ~ str_replace(site, "_ne", "_northeast"),
                          str_detect(site, "_nw") ~ str_replace(site, "_nw", "_northwest"),
                          str_detect(site, "_sw") ~ str_replace(site, "_sw", "_southwest"),
                          TRUE ~ site))

#filter for just JW data
Fig3_rate <- rate%>%
  filter(source == "Jane_Watson") %>% #filter for rate data (1988 - 2026)
  filter(site != "ed_king_?") %>% #remove sites that dont record density in certain time periods
  mutate(site = factor(site,           #manually (ew) change names to read largest positive slope to largest negative slopes 
                       levels = c(
                         "scotts_bay",
                         "grappler",
                         "aguilar_point",
                         "execution_rock",
                         "wizard",
                         "helby_island",
                         "self_point",
                         "whittlestone",
                         "prasiola",
                         "cape_beale",
                         "w_ed_king",
                         "ship_islands",
                         "seppings",
                         "lawton_point",
                         "cia_rock",
                         "kirby_point",
                         "village_bay",
                         "blowhole",
                         "taylor_ed_king",
                         "ed_king",
                         "taylor")))


#lets plot density through time per site, we will get a linear relationship from this and extract the slope to get a change in density through time across a site
Fig3_random_sites <- Fig3_rate %>%
  filter(!method == "perp_belt") %>%
  ggplot(aes(x = as.numeric(year), y = site_mean_density, colour = outplant)) +
  geom_point()+
  geom_smooth(method = "lm") +
  labs(x = "Year", y = "Abalone density (" ~m^-2*")", colour = "Recieved outplants?") + #add titles
  theme_classic()+ #white background
  theme(axis.title = element_text(size = 20), #increase axis text size
        legend.title = element_text(size = 18), #increase legend text size
        legend.text = element_text(size = 16))+
  scale_color_manual(values = c("grey65", "#CD64B5FF"))+
  guides(color = guide_legend(reverse = TRUE))+ #put yes status on the top of the legend
  scale_y_continuous(breaks = c(0,0.5,1,1.5,2,2.5, 3))+ #play with this so that we can see the full range of CI but also have real and relevant y axis limits (without we plot into -ve)+
  scale_x_continuous(breaks = c(1988,2007,2022)) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))+ #adjust angle to fit without overlap
  facet_wrap(~site, #show by site
             ncol = 5, #to get 7 plots across the 3 rows
             labeller = labeller(site = \(x) str_to_title(str_replace_all(x, "_", " ")))) + # edit names) 
  theme(strip.text = element_text(size = 6.5)) +# Decrease size value
  coord_cartesian(ylim = c(0, 3)) #use this to show relevant CI range

#plot 
Fig3_random_sites

#pull in the annual sites
Fig3_annual_sites <- Fig3_rate %>%
  filter(!method == "par_quad") %>%
  ggplot(aes(x = as.numeric(year), y = site_mean_density, colour = outplant)) +
  geom_point(shape = 0)+
  geom_smooth(method = "lm") +
  labs(x = "Year", colour = "Recieved outplants?") + #add titles
  theme_classic()+ #white background
  theme(axis.title = element_text(size = 20), #increase axis text size
        axis.title.y = element_blank()) + #remove y title for combined plot
  scale_color_manual(values = c("grey65", "#CD64B5FF"))+
  scale_y_continuous(breaks = c(0,0.5,1,1.5,2,2.5, 3))+ #play with this so that we can see the full range of CI but also have real and relevant y axis limits (without we plot into -ve)+
  scale_x_continuous() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))+ #adjust angle to fit without overlap
  facet_wrap(~site, #show by site
             ncol = 2, #to get 7 plots across the 3 rows
             labeller = labeller(site = \(x) str_to_title(str_replace_all(x, "_", " ")))) + # edit names) 
  theme(strip.text = element_text(size = 10)) + # Decrease size value
  coord_cartesian(ylim = c(0, 3)) #use this to show relevant CI range

#plot 
Fig3_annual_sites

#combine figs
Fig3_combined <- Fig3_random_sites | Fig3_annual_sites +
  plot_layout(widths = c(3, 1.5)) &
  theme(legend.position = "none")

Fig3_combined
#ggsave("figures/MSc/Fig3a.png", device = "png", height = 9, width = 12, dpi = 400)
#commented out so that when you run the code it doesn't save whats in your plot accidentally :)





#### Nov 5th: Kieran adding models for analysis of Jane's data ####

Fig3_rate
str(Fig3_rate)
count(Fig3_rate, year)

Fig3_glm <- Fig3_rate %>%
  #filter(method != "perp_belt") %>% #remove annual data for modelling 
  #notice that if you add the filter above you take a lot of the weight out of the non_outplant data that is rich in the annual surveys and this drives a non-significant pattern with the interaction but generates one with year
  mutate(year_decade = (year - mean(year, na.rm = TRUE)) / 10) %>% #attempt to make year continuous and see "change per decade"
  mutate(pre_post = case_when(year > 2003 ~ "post",
                              TRUE ~ "pre")) %>%
  mutate(outplant = case_when(site == "taylor_ed_king" ~ "no",
                              site == "aguilar_point" ~ "no",
                              TRUE ~ outplant))

count(Fig3_glm, outplant,site)  ## confirm that aguilar_point and taylor_ed_king is also now a no

str(Fig3_glm) #makes sense as wizard is double named the same and has one more year of annual data = 5 more observations
JW_abalone_density_7year

rate <- read.csv("data-processed/all_abalone_density.csv")
str(rate)
levels(as.factor(rate$method))
count(rate,method,site)
## par_quad
## perp_belt

str(Fig3_rate)
JaneAnnual=Fig3_glm[Fig3_glm$method == "perp_belt", ]
str(JaneAnnual)

count(JaneAnnual,pre_post, year)

levels(as.factor(JaneAnnual$pre_post))
JaneAnnual$pre_post=as.factor(JaneAnnual$pre_post)
# Make sure Pre/Post is ordered correctly
JaneAnnual$pre_post <- factor(
  JaneAnnual$pre_post,
  levels = c("pre", "post"))

## First draft (will replace with model)
# Calculate regression equations for each Site × Period
Equation_Data <- JaneAnnual %>%
  group_by(site, pre_post) %>%
  summarise(
    model = list(lm(site_mean_density ~ year)),
    .groups = "drop"
  ) %>%
  rowwise() %>%
  mutate(
    intercept = coef(model)[1],
    slope = coef(model)[2],
    r2 = summary(model)$r.squared,
    equation = paste0(
      pre_post,
      ": y = ",
      round(intercept, 2),
      ifelse(slope >= 0, " + ", " - "),
      abs(round(slope, 2)),
      "x",
      ", R² = ",
      round(r2, 2)
    )
  ) %>%
  ungroup()
Equation_Data

# Give equations different vertical positions
Equation_Data <- Equation_Data %>%
  group_by(site) %>%
  mutate(
    label_y = c(
      max(JaneAnnual$site_mean_density, na.rm = TRUE),
      max(JaneAnnual$site_mean_density, na.rm = TRUE) * 0.90
    )
  ) %>%
  ungroup()

# Plot
LinearRegression_JanesAnnual=ggplot(
  JaneAnnual,
  aes(
    x = year,
    y = site_mean_density,
    colour = pre_post)) +
  geom_point(
    size = 2.5,
    alpha = 0.8) +
  geom_smooth(
    method = "lm",
    formula = y ~ x,
    se = FALSE,
    linewidth = 1) +
  geom_text(
    data = Equation_Data,
    aes(
      x = -Inf,
      y = label_y,
      label = equation,
      colour = pre_post),
    inherit.aes = FALSE,
    hjust = -0.05,
    size = 4) +
  facet_wrap(
    ~ site,
    nrow = 1) +
  labs(
    x = "Year",
    y =   expression("Density (Abalone per" ~ m^2 * ") <-- Carter confirm this"),
    colour = NULL) +
  theme_classic() +
  theme(
    axis.text = element_text(size = 10),
    axis.title = element_text(size = 11),
    strip.text = element_text(
      size = 11,
      face = "bold"),
    legend.position = "bottom")

LinearRegression_JanesAnnual

#### Janes Annual Data, Model ####
str(JaneAnnual)

library(dplyr)
library(tidyr)
library(ggplot2)
library(glmmTMB)
library(DHARMa)
library(emmeans)

# Keep the two sites and clean factor levels
Model_Data <- JaneAnnual %>%
  filter(site %in% c("taylor", "wizard"), !is.na(site_mean_density), !is.na(year), !is.na(pre_post)) %>%
  droplevels() %>%
  mutate(site = factor(site, levels = c("taylor", "wizard")), pre_post = factor(pre_post, levels = c("pre", "post")))

# Find the first post year separately for each site
Change_Years <- Model_Data %>%
  filter(pre_post == "post") %>%
  group_by(site) %>%
  summarise(change_year = min(year), .groups = "drop")

# Centre year around the pre/post transition for each site
Model_Data <- Model_Data %>%
  left_join(Change_Years, by = "site") %>%
  mutate(year_rel = year - change_year)

# Check numbers of observations
count(Model_Data, site, pre_post)  ## carter confirm the minor difference makes sense

# Fit one model with both intercepts and slopes to differ by site and pre/post
Density_Model <- glmmTMB(site_mean_density ~ site * pre_post * year_rel, family = tweedie(link = "log"), data = Model_Data)
summary(Density_Model)

# Model diagnostics
Density_Model_Residuals <- simulateResiduals(Density_Model, n = 1000)
plot(Density_Model_Residuals) ## looks really good
testDispersion(Density_Model_Residuals)
testZeroInflation(Density_Model_Residuals)
# Compare pre and post slopes within each site
Slope_Comparison <- emtrends(Density_Model, pairwise ~ pre_post | site, var = "year_rel")
Slope_Comparison
Slope_Comparison$contrasts
# Estimated pre/post values at the transition year
Transition_Comparison <- emmeans(Density_Model, pairwise ~ pre_post | site, at = list(year_rel = 0), type = "response")
Transition_Comparison
# Create prediction ranges separately for each Site x Pre/Post combination
Pred_Data <- Model_Data %>%
  group_by(site, pre_post) %>%
  summarise(year_min = min(year), year_max = max(year), .groups = "drop") %>%
  rowwise() %>%
  mutate(year = list(seq(year_min, year_max, length.out = 100))) %>%
  unnest(year) %>%
  dplyr::select(-year_min, -year_max) %>%
  left_join(Change_Years, by = "site") %>%
  mutate(year_rel = year - change_year, site = factor(site, levels = levels(Model_Data$site)), pre_post = factor(pre_post, levels = levels(Model_Data$pre_post)))
# Predict on the model's link scale
Predictions <- predict(Density_Model, newdata = Pred_Data, type = "link", se.fit = TRUE)
# Back-transform predictions and 95% CI to the density scale
Pred_Data <- Pred_Data %>%
  mutate(pred = exp(Predictions$fit), lower = exp(Predictions$fit - 1.96 * Predictions$se.fit), upper = exp(Predictions$fit + 1.96 * Predictions$se.fit))
# View the actual predicted dataset
Pred_Data

## We are going to plot some information on the graph
# currently it's the SARA line, but anything can be added the same way

# Plot raw data + model predictions + 95% CI
SARA_Line <- data.frame(site = unique(Model_Data$site), x = 2003, xend = 2003, y = 0, yend = 1.2, label_y = 1.2)
Harvest_Line <- data.frame(site = unique(Model_Data$site), x = 1990, xend = 1990, y = 0, yend = 1.2, label_y = 1.2)
Density_Figure <- ggplot() +
  geom_ribbon(data = Pred_Data, aes(x = year, ymin = lower, ymax = upper, fill = pre_post), alpha = 0.20, colour = NA) +
  geom_line(data = Pred_Data, aes(x = year, y = pred, colour = pre_post), linewidth = 1.1) +
  geom_point(data = Model_Data, aes(x = year, y = site_mean_density, colour = pre_post), size = 2.5, alpha = 0.75) +
  annotate("rect",
           xmin = 2003, xmax = 2010,
           ymin = -Inf, ymax = Inf,
           fill = "grey80", alpha = 0.3) +
  annotate("text",
           x = 2006.5, y = 2.1,
           label = "Outplanting",
           vjust = 1.5, size = 2.5)+
  geom_segment(data = SARA_Line, aes(x = x, xend = xend, y = y, yend = yend), inherit.aes = FALSE, linewidth = 0.6, colour = "black") +
  geom_segment(data = Harvest_Line, aes(x = x, xend = xend, y = y, yend = yend), inherit.aes = FALSE, linewidth = 0.6, colour = "black") +
  geom_text(data = SARA_Line, aes(x = x, y = label_y, label = "SARA listed"), inherit.aes = FALSE, angle = 0, vjust = -0.15, hjust = 0.5, size = 2.5) +
  geom_text(data = Harvest_Line, aes(x = x, y = label_y, label = "Harvest ban"), inherit.aes = FALSE, angle = 0, vjust = -0.15, hjust = 0.5, size = 2.5) +
  facet_wrap(~site, nrow = 1,
             labeller = as_labeller(c("taylor" = "Taylor",
                                      "wizard" = "Wizard"))) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  scale_colour_manual(values = c("pre" = "#F8766D", "post" = "#00BFC4"), labels = c("pre" = "Pre-outplanting", "post" = "Post-outplanting"), name = NULL) +
  scale_fill_manual(values = c("pre" = "#F8766D", "post" = "#00BFC4"), labels = c("pre" = "Pre-outplanting", "post" = "Post-outplanting"), name = NULL) +
  labs(x = "Year", y = expression("Density (Abalone per" ~ m^2 * ")"), colour = NULL, fill = NULL) +
  theme_classic() +
  theme(axis.text = element_text(size = 10), axis.title = element_text(size = 11), strip.text = element_text(size = 11, face = "bold"), legend.position = "bottom")
Density_Figure


#### Predicted data points 
# Generate one fitted/predicted value for every raw observation
Model_Data <- Model_Data %>%
  mutate(predicted_density = predict(Density_Model, newdata = Model_Data, type = "response"),
         observation = row_number())
# Check that predicted and observed have the same number of values
nrow(Model_Data)
length(Model_Data$predicted_density)
# Compare observed and predicted values
t.test(Model_Data$site_mean_density, Model_Data$predicted_density, paired = TRUE)
## p-value is 0.97 so the take home is no difference between raw and predicted

# One important note, technically, the predictions above a fitted expected values (so like given model predict this)
# We can also generate a synthetic dataset 
set.seed(123)
Sim_Data <- simulate(Density_Model, nsim = 1)
Model_Data$simulated_density <- Sim_Data$sim_1
Model_Data$site_mean_density
t.test(Model_Data$site_mean_density, Model_Data$simulated_density, paired = TRUE) ## again we'll test it
## we'll also plot the t.test data
## p-value is 0.94. 
DataPredict <- Model_Data %>%
  mutate(observation = row_number()) %>%
  dplyr::select(observation, site, pre_post, site_mean_density, simulated_density) %>%
  pivot_longer(cols = c(site_mean_density, simulated_density), names_to = "type", values_to = "density") %>%
  mutate(type = recode(type, site_mean_density = "Observed", simulated_density = "Simulated"))
Observed_Simulated_Plot <- ggplot(DataPredict, aes(x = observation, y = density, colour = type)) +
  geom_point(size = 2, shape = 1) +
  scale_colour_manual(values = c("Observed" = "red", "Simulated" = "black")) +
  theme_classic() +
  theme(legend.position = "top", legend.title = element_blank(), legend.text = element_text(size = 13, colour = "black"), axis.text = element_text(colour = "black"), text = element_text(size = 15, colour = "black")) +
  labs(x = "Observation", y = expression("Density (Abalone per" ~ m^2 * ")"))
# I feel like a take home of this approach is that raw date, predictions, expected, etc. should be similar if you do the modelling well


## we can then plot these
SARA_Line1 <- data.frame(site = c("taylor", "wizard"), x = c(2003, 2003), xend = c(2003, 2003), y = c(0, 0), yend = c(1.2, 1.2), label_y = c(2.08, 2.08))
Harvest_Line1 <- data.frame(site = c("taylor", "wizard"), x = 1990, xend = 1990, y = 0, yend = 1.2, label_y = 1.2)

Simulated_Figure <- ggplot() +
  geom_ribbon(data = Pred_Data, aes(x = year, ymin = lower, ymax = upper, fill = pre_post), alpha = 0.20, colour = NA) +
  geom_line(data = Pred_Data, aes(x = year, y = pred, colour = pre_post), linewidth = 1.1) +
  geom_point(data = Model_Data, aes(x = year, y = simulated_density, colour = pre_post), size = 2.5, alpha = 0.8) +
  annotate("rect",
           xmin = 2003, xmax = 2010,
           ymin = -Inf, ymax = Inf,
           fill = "grey80", alpha = 0.3) +
  annotate("text",
           x = 2006.5, y = 2.1,
           label = "Outplanting",
           vjust = 1.5, size = 2.5)+
  geom_segment(data = SARA_Line1, aes(x = x, xend = xend, y = y, yend = yend), inherit.aes = FALSE, linewidth = 0.6, colour = "black") +
  geom_segment(data = Harvest_Line1, aes(x = x, xend = xend, y = y, yend = yend), inherit.aes = FALSE, linewidth = 0.6, colour = "black") +
  geom_text(data = SARA_Line, aes(x = x, y = 1.2, label = "SARA Listed"), inherit.aes = FALSE, angle = 0, vjust = -0.2, hjust = 0.5, size = 2.5) +
  geom_text(data = Harvest_Line1, aes(x = x, y = 1.2, label = "Harvest ban"), inherit.aes = FALSE, angle = 0, vjust = -0.2, hjust = 0.5, size = 2.5) +
  facet_wrap(~site, nrow = 1,
             labeller = as_labeller(c("taylor" = "Taylor",
                                      "wizard" = "Wizard"))) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  scale_colour_manual(values = c("pre" = "#F8766D", "post" = "#00BFC4"), labels = c("pre" = "Pre-outplanting", "post" = "Post-outplanting")) +
  scale_fill_manual(values = c("pre" = "#F8766D", "post" = "#00BFC4"), guide = "none") +
  labs(x = "Year", y = expression("Density (Abalone per" ~ m^2 * ")"), colour = NULL) +
  theme_classic() +
  theme(axis.text = element_text(size = 10), axis.title = element_text(size = 11), strip.text = element_text(size = 11, face = "bold"), legend.position = "bottom")
Simulated_Figure


## Summary
LinearRegression_JanesAnnual ## initial linear model
Density_Figure   ## modeled values with raw data plotted
Simulated_Figure ## modeled values with prediced data plotted

## The model is valid 
plot(Density_Model_Residuals)
testDispersion(Density_Model_Residuals)
testZeroInflation(Density_Model_Residuals)
t.test(Model_Data$site_mean_density, Model_Data$simulated_density, paired = TRUE) ## again we'll test it
Observed_Simulated_Plot

plot(Density_Model_Residuals)
testDispersion(Density_Model_Residuals)
testZeroInflation(Density_Model_Residuals)
Observed_Simulated_Plot

# Exporting
## if you use this, you'll want to tinker the dimensions a bit cause I'm just guessing
Diagnostics_Figure_2x2 <- DHARMa_Plot + Dispersion_Plot + ZeroInflation_Plot + Observed_Simulated_Plot
ggsave("figures/MSc/Model_Diagnostics_2x2.png", Diagnostics_Figure_2x2, width = 18, height = 18, units = "in", dpi = 600)

Simulated_Figure
ggsave("figures/MSc/JaneAnnualSurvey_Simulated_Figure.png", Simulated_Figure, width = 9, height = 5, units = "in", dpi = 600)







#### Jane Random Surveys #### 
JaneRandom=Fig3_glm[Fig3_glm$method == "par_quad", ]
count(JaneRandom,site,outplant)
str(JaneRandom)
hist(JaneRandom$site_mean_density)

### Inital examination Nov 1st 2026
JaneRandom_Model1 <- glmmTMB(site_mean_density ~ pre_post*outplant+ (1| site), family = tweedie(link = "log"), data = JaneRandom)
#can you bake in "in that pre category are outplant yes different than outplant no"
#make a boxplot of these 4 variables to determine this

summary(JaneRandom_Model1)
emm=emmeans(JaneRandom_Model1,~pre_post|outplant,type="response")
pairs(emm)

#to maintain degrees of freedom but just compare the effect of quadrat vs belt 
emmean_simple_pre_post <- emmeans(JaneRandom_Model1, pairwise ~ c(outplant, pre_post), simple = "pre_post")

emmean_simple_pre_post

#make a boxplot of these 4 variables

JaneRandom$year=as.factor(JaneRandom$year)
aggregate(site_mean_density~pre_post+outplant+year, data=JaneRandom,FUN=mean)

aggregate(site_mean_density~pre_post+outplant+year, data=JaneRandom,FUN=mean)

JaneRandom %>% 
  group_by(pre_post,outplant,year)%>%
summarise(
  mean_density=mean(site_mean_density),
  sd_density=sd(site_mean_density),
  .groups="drop")
  
  
JaneRandom %>% 
  group_by(year)%>%
  summarise(
    mean_density=mean(site_mean_density),
    sd_density=sd(site_mean_density),
    .groups="drop")

#check via boxplot with medium outplant sites (n=4)
#make df without annual but with medium outplant sites
medium_outplant_JW <- Fig3_rate %>%
  #filter(method != "perp_belt") %>% #remove annual data for modelling 
  #notice that if you add the filter above you take a lot of the weight out of the non_outplant data that is rich in the annual surveys and this drives a non-significant pattern with the interaction but generates one with year
  mutate(year_decade = (year - mean(year, na.rm = TRUE)) / 10) %>% #attempt to make year continuous and see "change per decade"
  mutate(pre_post = case_when(year > 2003 ~ "post",
                              TRUE ~ "pre")) %>%
  filter(method == "par_quad")
ggplot(medium_outplant_JW,
       aes(x = factor(year), y = site_mean_density, fill = outplant)) +
  geom_boxplot(position = position_dodge()) +
  scale_fill_manual(values = c("yes" = "lightblue",
                               "no" = "lightpink"), 
                    breaks = c("yes", "no")) +
  labs(
    x = "Year",
    y = expression("Abalone density (" ~m^-2*")"),
    fill = "Outplant status"
  ) +
  theme_minimal()

#check via boxplot with primary outplant sites (n=2)
ggplot(JaneRandom, aes(x = year, y = site_mean_density, fill = outplant)) +
  geom_boxplot(position = position_dodge()) +
  scale_fill_manual(values = c("yes" = "lightblue",
                               "no" = "lightpink"),
                    breaks = c("yes", "no")) +
  labs(
    x = "Year",
    y = expression("Abalone density (" ~m^-2*")"),
    fill = "Outplant status"
  ) +
  theme_minimal()
#based off this, it almost makes sense to not even consider pre / post as a grouping, and instead just have year and outplant


#model based off main outplants
JaneRandom_Model2 <- glmmTMB(site_mean_density ~ as.factor(year)*outplant+ (1| site), family = tweedie(link = "log"), data = JaneRandom)
plot(simulateResiduals(JaneRandom_Model2)) #looks good
summary(JaneRandom_Model2)

#model based off medium outplants
JaneRandom_Model3 <- glmmTMB(site_mean_density ~ as.factor(year)*outplant+ (1| site), family = tweedie(link = "log"), data = medium_outplant_JW)
plot(simulateResiduals(JaneRandom_Model3)) #looks good
summary(JaneRandom_Model3)
## Nov 1 Jane check end 

#### Nov 5 Update, model of Jane Random Data ####
str(JaneRandom)
count(JaneRandom,year,outplant)

JaneRandom <- JaneRandom %>%
  droplevels() %>%
  mutate(year = factor(year, levels = c("1988", "1994", "2007", "2022")), outplant = factor(outplant, levels = c("no", "yes")))
Density_Model_Jane <- glmmTMB(site_mean_density ~ year * outplant + (1 | site), family = tweedie(link = "log"), data = JaneRandom)
summary(Density_Model_Jane)

## testing the quality of the model
Jane_Residuals <- simulateResiduals(Density_Model_Jane, n = 1000)
plot(Jane_Residuals)
testDispersion(Jane_Residuals)
testZeroInflation(Jane_Residuals)

Jane_Residuals <- simulateResiduals(Density_Model_Jane, n = 1000)
plot(Jane_Residuals)
testDispersion(Jane_Residuals)
testZeroInflation(Jane_Residuals)
# Generate one synthetic dataset from the fitted model
set.seed(123)
Jane_Sim <- simulate(Density_Model_Jane, nsim = 1)
JaneRandom$simulated_density <- Jane_Sim$sim_1
# Check that observed and simulated data sets have the same number of values
nrow(JaneRandom)
length(JaneRandom$simulated_density)
# Compare observed and simulated values
Jane_Sim_ttest <- t.test(JaneRandom$site_mean_density, JaneRandom$simulated_density, paired = TRUE)
Jane_Sim_ttest ## again, no sign difference between raw and predicted data

## let's plot it
Jane_DataPredict <- JaneRandom %>%
  mutate(observation = row_number()) %>%
  dplyr::select(observation, year, outplant, site_mean_density, simulated_density) %>%
  pivot_longer(cols = c(site_mean_density, simulated_density), names_to = "type", values_to = "density") %>%
  mutate(type = recode(type, site_mean_density = "Observed", simulated_density = "Simulated"))
Jane_Observed_Simulated_Plot <- ggplot(Jane_DataPredict, aes(x = observation, y = density, colour = type)) +
  geom_point(size = 2, shape = 1) +
  scale_colour_manual(values = c("Observed" = "red", "Simulated" = "black")) +
  theme_classic() +
  theme(legend.position = "top", legend.title = element_blank(), legend.text = element_text(size = 13, colour = "black"), axis.text = element_text(colour = "black"), text = element_text(size = 15, colour = "black")) +
  labs(x = "Observation", y = expression("Abalone density (" * m^-2 * ")"))
Jane_Observed_Simulated_Plot

## running stats on this data
Jane_EMM <- emmeans(Density_Model_Jane, ~ outplant | year, type = "response")
Jane_Pred <- as.data.frame(Jane_EMM)
Jane_Pred
Jane_Contrasts <- pairs(Jane_EMM, adjust = "holm")
Jane_Contrasts ## 2022 is sign different, while all other years aren't

Jane_EMM_Year <- emmeans(Density_Model_Jane, ~ year | outplant, type = "response")
Jane_Year_Contrasts <- pairs(Jane_EMM_Year, adjust = "tukey")
Jane_Year_Contrasts ## this looks at within outplant status 

Jane_Pred_Figure <- ggplot() +
  geom_point(data = JaneRandom, aes(x = year, y = site_mean_density, colour = outplant), position = position_jitterdodge(jitter.width = 0.08, dodge.width = 0.35), size = 2, alpha = 0.45) +
  geom_errorbar(data = Jane_Pred, aes(x = year, ymin = asymp.LCL, ymax = asymp.UCL, colour = outplant, group = outplant), position = position_dodge(width = 0.35), width = 0.12, linewidth = 0.7) +
  geom_point(data = Jane_Pred, aes(x = year, y = response, colour = outplant, group = outplant), position = position_dodge(width = 0.35), size = 3) +
  scale_colour_manual(values = c("no" = "grey60", "yes" = "#CD64B5"), labels = c("no" = "No", "yes" = "Yes")) +
  #guides(color = guide_legend(reverse = TRUE)) + #reverse legend to get yes on top
  labs(x = "Year", y = expression("Abalone density (" * m^-2 * ")"), colour = "Outplant status") +
  theme_classic() +
  theme(axis.text = element_text(size = 10), axis.title = element_text(size = 11), legend.position = "bottom")
Jane_Pred_Figure

## matrix of linear relationships ##
str(JaneRandom)

## we'll do this as a first pass then come back to check the model in detail
# I'm worried about so many predictions with min data (but lets see how it fits first)

# numeric year and centre it for the model
JaneRandom <- JaneRandom %>%
  mutate(year_num = as.numeric(as.character(year)),
         year_centered = (year_num - min(year_num, na.rm = TRUE)) / 10) #sets intercept as time 1988 (previously had this centered and it showed a nearly significant effect in 2005 for the outplantyes intercept, which would be misleading)
# Fit model: overall effect of outplant status, with site-specific intercepts and slopes
Jane_Site_Model <- glmmTMB(site_mean_density ~ year_centered * outplant + (1| site),
                           family = tweedie(link = "log"),
                           data = JaneRandom)
summary(Jane_Site_Model)


# Diagnostics
Jane_Site_Residuals <- simulateResiduals(Jane_Site_Model, n = 1000)
plot(Jane_Site_Residuals)  ## much better then I thought it would be
testDispersion(Jane_Site_Residuals)
testZeroInflation(Jane_Site_Residuals)
# Create a continuous prediction sequence for every site
Jane_Site_Pred <- JaneRandom %>%
  dplyr::select(site, outplant) %>%
  distinct() %>%
  tidyr::crossing(year_num = seq(1988, 2022, length.out = 100)) %>%
  mutate(year_centered = (year_num - 1988) / 10) #previously (year_centered = (year_num - 2005) / 10) which made the error bars look a lot cleaner but it doesn't match our modeled time frame
# Generate site-specific predictions INCLUDING random effects
Jane_Site_Predict <- predict(Jane_Site_Model,
                             newdata = Jane_Site_Pred,
                             type = "link",
                             se.fit = TRUE,
                             re.form = NULL)
# Back-transform predictions and confidence intervals
Jane_Site_Pred <- Jane_Site_Pred %>%
  mutate(pred = exp(Jane_Site_Predict$fit),
         lower = exp(Jane_Site_Predict$fit - 1.96 * Jane_Site_Predict$se.fit),
         upper = exp(Jane_Site_Predict$fit + 1.96 * Jane_Site_Predict$se.fit))
# Plot site-specific predictions + raw observations
Jane_Site_Figure <- ggplot() +
  geom_ribbon(data = Jane_Site_Pred, aes(x = year_num, ymin = lower, ymax = upper, fill = outplant), alpha = 0.20, colour = NA) +
  geom_line(data = Jane_Site_Pred, aes(x = year_num, y = pred, colour = outplant), linewidth = 1.1) +
  geom_point(data = JaneRandom, aes(x = year_num, y = site_mean_density, colour = outplant), size = 2.5, alpha = 0.8) +
  facet_wrap(~site, ncol = 5, 
             labeller = labeller(site = \(x) str_to_title(str_replace_all(x, "_", " ")))) + # edit names
  scale_colour_manual(values = c("yes" = "#CD64B5", "no" = "grey60"),
                      labels = c("yes" = "yes", "no" = "no")) +
  scale_fill_manual(values = c("yes" = "#CD64B5", "no" = "grey60"),
                    guide = "none") +
  scale_x_continuous(breaks = c(1988, 2007, 2022)) +
  scale_y_continuous(limits = c(-0.2, NA), expand = expansion(mult = c(0, 0.05))) +
  labs(x = "Year", y = expression("Abalone density (" * m^-2 * ")"), colour = "Outplant") +
  theme_classic() +
  theme(axis.text = element_text(size = 8),
        axis.text.x = element_text(angle = 45, hjust = 1),
        axis.title = element_text(size = 11),
        strip.text = element_text(size = 9),
        legend.position = "right") +
  guides(color = guide_legend(reverse = TRUE)) #reverse legend to get yes on top
Jane_Site_Figure
##

# #ggsave(
#   filename = "figures/MSc/Abalone_Jane_Site_Figure.png",
#   plot = Jane_Site_Figure,
#   width = 20,
#   height = 16,
#   units = "cm",
#   dpi = 900,
#   bg = "white")

## note, the points are raw not predicted data but predictions are easy to add
# although I think in this case (and really most cases) it's nice to have raw data
# cause you then see if your model matches your raw data, if you have predictions 
# you just see if your predictions match your prediction ahh

#attempt slope figure Nov 16th, 2026
#Explanation: Because we are modelling on the Log scale we have altered our relationship to match linear predictions from our exponential growth ones! All the log transformation does is change the absolute value between our relationship, not the proportion of change (this is why we can back transform (exponent) our estimates to get "real life" values of effect). So, all this is to say because we are modelling in "log land" we can get a fixed slope in log space using emtrends from our real model.
Time_Slopes <- emtrends(
  Jane_Site_Model,
  specs = ~ outplant, #getting a coefficient for each category (then we will apply to the aboslute density at the selected year to get a slope of the line at that modeled time period)
  var = "year_centered")

Time_Slopes <- as.data.frame(Time_Slopes)

#2022
Jane_2022 <- JaneRandom %>%
  filter(year_num == 2022)

Jane_2022_Slopes <- Jane_2022 %>%
  left_join(
    Time_Slopes %>%
      dplyr::select(outplant, year_centered.trend),
    by = "outplant"
  ) %>%
  mutate(
    site_slope = site_mean_density *
      year_centered.trend / 10
  )

ggplot(Jane_2022_Slopes,
       aes(x = site_slope, y = site)) +
  geom_vline(xintercept = 0,
             linetype = "dashed",
             colour = "grey50") +
  geom_point(size = 2.5) +
  theme_classic() +
  labs(
    x = "Instantaneous density change (abalone/m²/year)",
    y = "Site"
  )

#2007
Jane_2007 <- JaneRandom %>%
  filter(year_num == 2007)

Jane_2007_Slopes <- Jane_2007 %>%
  left_join(
    Time_Slopes %>%
      dplyr::select(outplant, year_centered.trend),
    by = "outplant"
  ) %>%
  mutate(
    site_slope = site_mean_density *
      year_centered.trend / 10
  )

ggplot(Jane_2007_Slopes,
       aes(x = site_slope, y = site)) +
  geom_vline(xintercept = 0,
             linetype = "dashed",
             colour = "grey50") +
  geom_point(size = 2.5) +
  theme_classic() +
  labs(
    x = "Instantaneous density change (abalone/m²/year)",
    y = "Site"
  )
#it takes the average slope which is -ve for outplant sites and applies it to the coefficient for each site... so all non-ouptlant sites essentially forced to have -ve recovery... Not super accurate 

#Trying to add random effects of site considered by year_centered so that each site can have a calculated temporal slope with its own baseline density and we can measure rate change through time across sites and outplant categories 

Jane_Site_Model_Rate <- glmmTMB(
  site_mean_density ~ year_centered * outplant +
    (year_centered | site),
  family = tweedie(link = "log"),
  data = JaneRandom)

# Diagnostics
Jane_Site_Residuals2 <- simulateResiduals(Jane_Site_Model_Rate, n = 1000)
plot(Jane_Site_Residuals2)  ## much better then I thought it would be
testDispersion(Jane_Site_Residuals2)
testZeroInflation(Jane_Site_Residuals2)

summary(Jane_Site_Model_Rate) #output remains the same (but we loose df? so its capacity to detect differences should be reduced?)

#Alternatively 
Jane_Site_Model_Rate_2 <- glmmTMB(
  site_mean_density ~ year_centered * outplant +
    (1 + year_centered || site),
  family = tweedie(link = "log"),
  data = JaneRandom)

summary(Jane_Site_Model_Rate_2)

#compare all models 
AIC(Jane_Site_Model, Jane_Site_Model_Rate, Jane_Site_Model_Rate_2, Density_Model_Jane)

VarCorr(Jane_Site_Model_Rate)

glmmTMB::diagnose(Jane_Site_Model_Rate)

performance::check_singularity(Jane_Site_Model_Rate)

performance::check_model(Jane_Site_Model_Rate) #looks good

# Extract fixed effects
fixed_effects <- fixef(Jane_Site_Model_Rate)$cond

# Extract site-specific random effects
site_effects <- ranef(Jane_Site_Model_Rate)$cond$site

# Extract site-specific slopes
Site_Slopes <- tibble(
  site = rownames(site_effects),
  random_slope = site_effects[, "year_centered"]
) %>%
  left_join(
    JaneRandom %>% distinct(site, outplant),
    by = "site"
  ) %>%
  mutate(
    slope = fixed_effects["year_centered"] +
      random_slope +
      if_else(
        outplant == "yes",
        fixed_effects["year_centered:outplantyes"],
        0
      )
  )

Site_Slopes <- Site_Slopes %>%
  mutate(
    percent_change_decade = 100 * (exp(slope) - 1),
    trend = case_when(
      slope > 0 ~ "Increasing",
      slope < 0 ~ "Decreasing",
      TRUE ~ "No change"
    )
  ) %>%
  arrange(slope)

ggplot(Site_Slopes,
       aes(x = percent_change_decade,
           y = reorder(site, percent_change_decade),
           colour = outplant)) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    colour = "grey50"
  ) +
  geom_point(size = 3) +
  scale_colour_manual(
    values = c(
      "no" = "grey65",
      "yes" = "#CD64B5FF"
    ),
    labels = c("No", "Yes")
  ) +
  labs(
    x = "Estimated change in density per decade (%)",
    y = "Site",
    colour = "Received outplants?"
  ) +
  theme_classic()

#lets add CI's -> we must bootstrap to do so

get_site_slopes <- function(model, data) {
  
  # Extract population-level (fixed) coefficients
  fixed_effects <- fixef(model)$cond
  
  # Extract each site's random intercept and random slope
  site_effects <- ranef(model)$cond$site
  
  # Calculate the complete slope for every site
  tibble(
    site = rownames(site_effects),
    random_slope = site_effects[, "year_centered"]
  ) %>%
    left_join(
      data %>% distinct(site, outplant),
      by = "site"
    ) %>%
    mutate(
      slope = unname(fixed_effects["year_centered"]) +
        random_slope +
        if_else(
          outplant == "yes",
          unname(fixed_effects["year_centered:outplantyes"]),
          0
        )
    )
}

#extract slopes from original model
Site_Slopes <- get_site_slopes(
  Jane_Site_Model_Rate,
  JaneRandom)

Site_Slopes #why is the grappler random slope -ve?

#set seed 
set.seed(123)

# Number of bootstrap simulations
B <- 1000

# Simulate new response datasets from the fitted model
Simulated_Data_Carter <- simulate(
  Jane_Site_Model_Rate,
  nsim = B)

Bootstrap_Slopes <- map_dfr(seq_len(B), function(i) {
  
  # Replace the original response with the simulated response
  Boot_Data <- JaneRandom
  Boot_Data$site_mean_density <- Simulated_Data_Carter[[i]]
  
  # Refit the original model
  Boot_Model <- tryCatch(
    update(Jane_Site_Model_Rate, data = Boot_Data),
    error = function(e) NULL)
  
  # Skip failed model fits
  if (is.null(Boot_Model)) return(NULL)
  
  # Skip fits with a non-positive-definite Hessian
  if (!isTRUE(Boot_Model$sdr$pdHess)) return(NULL)
  
  # Extract the site-specific slopes
  get_site_slopes(Boot_Model, Boot_Data) %>%
    mutate(iteration = i)
  
})

# Calculate 95% CIs and convert slopes to annual percentage change
Site_Slope_CI <- Bootstrap_Slopes %>%
  group_by(site) %>%
  summarise(
    lower_slope = quantile(slope, 0.025, na.rm = TRUE),
    upper_slope = quantile(slope, 0.975, na.rm = TRUE),
    successful_bootstraps = n(),
    .groups = "drop"
  ) %>%
  left_join(Site_Slopes, by = "site") %>%
  mutate(
    # Convert decade slopes to annual slopes
    annual_slope = slope / 10,
    lower_annual = lower_slope / 10,
    upper_annual = upper_slope / 10,
    
    # Convert to percentage change per year
    percent_change = 100 * (exp(annual_slope) - 1),
    lower_percent = 100 * (exp(lower_annual) - 1),
    upper_percent = 100 * (exp(upper_annual) - 1)
  ) %>%
  arrange(annual_slope)

Site_Slope_CI

#plot
ggplot(
  Site_Slope_CI,
  aes(
    x = percent_change,
    y = reorder(site, percent_change),
    colour = outplant
  )
) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    colour = "grey50"
  ) +
  geom_segment(
    aes(
      x = lower_percent,
      xend = upper_percent,
      y = reorder(site, percent_change),
      yend = reorder(site, percent_change)
    ),
    linewidth = 0.8
  ) +
  geom_point(size = 3) +
  scale_colour_manual(
    values = c(
      "no" = "grey65",
      "yes" = "#CD64B5FF"
    ),
    labels = c(
      "no" = "No",
      "yes" = "Yes"
    )
  ) +
  labs(
    x = "Estimated change in density per year (%)",
    y = "Site",
    colour = "Received outplants?"
  ) +
  theme_classic()

#looking on log scale
Site_Slope_CI %>%
  dplyr::select(
    site,
    slope,
    lower_slope,
    upper_slope
  )

#plot on log scale 
ggplot(
  Site_Slope_CI,
  aes(
    x = slope,
    y = reorder(site, slope),
    colour = outplant
  )
) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    colour = "grey50"
  ) +
  geom_segment(
    aes(
      x = lower_slope,
      xend = upper_slope,
      y = reorder(site, slope),
      yend = reorder(site, slope)
    ),
    linewidth = 0.8
  ) +
  geom_point(size = 3) +
  scale_colour_manual(
    values = c(
      "no" = "grey65",
      "yes" = "#CD64B5FF"
    )
  ) +
  labs(
    x = "Site-specific temporal slope (log-density scale, per decade)",
    y = "Site",
    colour = "Received outplants?"
  ) +
  theme_classic()

#check boot straps of all sites (notice outplants have the only real discrepancy)
Bootstrap_Slopes %>%
  #filter(site %in% c("scotts_bay", "grappler")) %>%
  ggplot(aes(x = slope, fill = site)) +
  geom_density(alpha = 0.4) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  facet_wrap(~site, scales = "free_y") +
  theme_classic() +
  labs(
    x = "Site-specific temporal slope (log-density scale)",
    y = "Bootstrap density"
  )

#now make a grouped forest plot rather than a by site comparison
Group_Slopes <- emtrends(
  Jane_Site_Model_Rate,
  specs = ~ outplant,
  var = "year_centered"
)

summary(Group_Slopes, infer = c(TRUE, TRUE))

#convert slope into change per year rather than decade
Group_Slope_Data <- Group_Slope_CI %>%
  mutate(
    annual_slope = year_centered.trend / 10,
    lower_annual = asymp.LCL / 10,
    upper_annual = asymp.UCL / 10,
    
    percent_change = 100 * (exp(annual_slope) - 1),
    lower_percent = 100 * (exp(lower_annual) - 1),
    upper_percent = 100 * (exp(upper_annual) - 1),
    
    outplant = factor(
      outplant,
      levels = c("no", "yes"),
      labels = c("Non-outplant", "Outplant")
    )
  )

Group_Slope_Data

#grouped forest plot
ggplot(
  Group_Slope_Data,
  aes(
    x = percent_change,
    y = outplant,
    colour = outplant
  )
) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    colour = "grey50"
  ) +
  geom_segment(
    aes(
      x = lower_percent,
      xend = upper_percent,
      yend = outplant
    ),
    linewidth = 1
  ) +
  geom_point(size = 4) +
  scale_colour_manual(
    values = c(
      "Non-outplant" = "grey65",
      "Outplant" = "#CD64B5FF"
    )
  ) +
  labs(
    x = "Estimated change in density per year (%)",
    y = NULL,
    colour = "Site group"
  ) +
  theme_classic() +
  theme(
    legend.position = "none"
  )


#isolate time period I want = 2009.293
Jane_Random_Forest <- Jane_Site_Pred %>%
  filter(abs(year_num - 2009.980) < 0.001) %>% #have to add a tiny range as cant isolate data under the exact decimal point
  ggplot(aes(x = pred, y = site, colour = outplant)) +
  geom_point(size = 2.5)+
  geom_errorbar(
    aes(
      xmin = lower,
      xmax = upper,
      y = site), size = 1.2, width = 0.2)+
  theme_classic()+
  scale_color_manual(values = c("grey65", "#CD64B5FF"))+
  labs(x = "Rate of recovery", y = "Site", colour = "Recieved outplants?")+
  theme(axis.title = element_text(size = 18))+
  scale_y_discrete(labels = \(x) str_to_title(str_replace_all(x, "_", " ")))+
  geom_vline(xintercept = 0, linetype = "dotted") + #insert 0 line to show direction of slopes
  guides(color = guide_legend(reverse = TRUE))

Jane_Random_Forest

  mutate(site = fct_reorder(site, estimate)) %>% #this orders the sites by largest estimate to smallest estimate
  ggplot(aes(x = estimate, y = site, colour = outplant)) +
  geom_point(size = 2.5)+
  geom_errorbar(
    aes(
      xmin = estimate - std.error,
      xmax = estimate + std.error,
      y = site), size = 1.2, width = 0.2)+
  theme_classic()+
  scale_color_manual(values = c("grey65", "#CD64B5FF"))+
  labs(x = "Rate of recovery", y = "Site", colour = "Recieved outplants?")+
  theme(axis.title = element_text(size = 18))+
  scale_y_discrete(labels = \(x) str_to_title(str_replace_all(x, "_", " ")))+
  geom_vline(xintercept = 0, linetype = "dotted") + #insert 0 line to show direction of slopes
  guides(color = guide_legend(reverse = TRUE))



##






#







#

#okay, lets now get the slope of each line in this plot to then plot change in density through time
slopes_Fig3 <- Fig3_rate %>%
  mutate(site = case_when(site == "wizard" & method == "perp_belt" ~ "wizard_north",
    TRUE ~ site)) %>%
  nest_by(site)%>% #like group by but gives it a key
  mutate(fit = list(lm(site_mean_density ~ year, data = data)))%>% #this should run multiple linear models on the separate sites so we get a slope per site
  reframe(tidy(fit)) %>%
  filter(term == "year")%>%
  mutate(outplant = case_when(str_detect(site, "scotts_bay") ~"yes", #add a column for outplant level
                              str_detect(site, "aguilar_point") ~"yes",
                              str_detect(site, "grappler") ~"yes",
                              str_detect(site, "taylor_ed_king") ~"yes",
                              str_detect(site, "sandford_sw") ~"yes",
                              str_detect(site, "helby_sw") ~"yes",
                              TRUE ~ "no")) %>%
  mutate(method = case_when(str_detect(site, "wizard_north") ~"perp_belt", #add a column for method level
                              str_detect(site, "taylor") ~"perp_belt",
                              TRUE ~ "par_quad"))
  
#test
slopes_Fig3_plot <- slopes_Fig3 %>%
  mutate(site = fct_reorder(site, estimate)) %>% #this orders the sites by largest estimate to smallest estimate
  ggplot(aes(x = estimate, y = site, colour = outplant, shape = method)) +
  geom_point(size = 3)+
  scale_shape_manual(values = c(16, 0)) +
  geom_errorbar(
    aes(
      xmin = estimate - std.error,
      xmax = estimate + std.error,
      y = site), size = 1.2, width = 0.2)+
  theme_classic()+
  theme(axis.title = element_text(size = 19), #increase axis text size
        legend.title = element_text(size = 17), #increase legend text size
        legend.text = element_text(size = 15),
        legend.position = "none") + #remove legend up so can have one legend in patched figure 1
  scale_color_manual(values = c("grey65", "#CD64B5FF"))+
  labs(x = "Rate of abalone density change through time", y = "Site", colour = "Recieved outplants?")+
  scale_y_discrete(labels = \(x) str_to_title(str_replace_all(x, "_", " ")))+
  scale_x_continuous(breaks = c(-0.025, 0.00, 0.05)) + #add -ve x landmark 
  geom_vline(xintercept = 0, linetype = "dotted")  #insert 0 line to show direction of slopes
  #scale_linetype_manual(name = "Recovery?",values = c("Recovering?" = "dotted"))+ # try to add legend item for dashed line - not working


slopes_Fig3_plot <- slopes_Fig3 %>%
  mutate(site = fct_reorder(site, estimate)) %>% #this orders the sites by largest estimate to smallest estimate
  ggplot(aes(x = estimate, y = site, colour = outplant, shape = method)) +
  geom_point(size = 3)+
  scale_shape_manual(values = c(16, 0)) +
  geom_errorbar(
    aes(
      xmin = estimate - std.error,
      xmax = estimate + std.error,
      y = site), size = 1.2, width = 0.2)+
  theme_classic()+
  theme(axis.title = element_text(size = 19), #increase axis text size
        legend.title = element_text(size = 17), #increase legend text size
        legend.text = element_text(size = 15),
        legend.position = "none") + #remove legend up so can have one legend in patched figure 1
  scale_color_manual(values = c("grey65", "#CD64B5FF"))+
  labs(x = "Rate of abalone density change through time", y = "Site", colour = "Recieved outplants?")+
  scale_y_discrete(labels = \(x) str_to_title(str_replace_all(x, "_", " ")))+
  scale_x_continuous(breaks = c(-0.025, 0.00, 0.05)) + #add -ve x landmark 
  geom_vline(xintercept = 0, linetype = "dotted") + #insert 0 line to show direction of slopes
  #scale_linetype_manual(name = "Recovery?",values = c("Recovering?" = "dotted"))+ # try to add legend item for dashed line - not working
  guides(color = guide_legend(reverse = TRUE)) #put yes status on the top of the legend
#geom_phylopic(data= silhouette_df_abalone, aes(x=img_x, y = img_y, uuid = abalone_uuid), height = 4, inherit.aes = FALSE) #use the rphylopic package alongside the data frame we created to place the image in space (altering image size with the height function)

#plot
slopes_Fig3_plot

#bring all Fig 3 together
Fig3_combined / slopes_Fig3_plot +
  plot_layout(guides = "collect")+ #bring legend to middle of the patchwork grid
  plot_annotation(tag_levels = list(c('(a)', '(b)', '(c)')))

#model
Fig3_model_test <-lmer(site_mean_density ~ outplant + factor(year) + ( 1| site), data= Fig3_rate)
check_model(Fig3_model_test, show_dots = FALSE) # will not let me check for normalcy 
plot(simulateResiduals(Fig3_model_test))


Fig3_model <-lm(site_mean_density ~ outplant * year, data= Fig3_rate)
check_model(Fig3_model_test, show_dots = FALSE) # will not let me check for normalcy 
plot(simulateResiduals(Fig3_model_test))
summary(Fig3_model)


simulate_residuals(Fig3_model)

#model
descdist(Fig3_glm$site_mean_density) #looks like gamma but has 0s so try tweedie
Fig3_glm <- Fig3_rate %>%
  #filter(method != "perp_belt") %>% #remove annual data for modelling 
  #notice that if you add the filter above you take a lot of the weight out of the non_outplant data that is rich in the annual surveys and this drives a non-significant pattern with the interaction but generates one with year
  mutate(year_decade = (year - mean(year, na.rm = TRUE)) / 10) %>% #attempt to make year continuous and see "change per decade"
  mutate(pre_post = case_when(year > 2003 ~ "pre",
                          TRUE ~ "post"))
Fig3_model_GLM <- glmmTMB(site_mean_density ~ outplant * year_decade * pre_post + (1| site), family = tweedie(link = "log"), data = Fig3_glm) 

#test
Fig3_model_GLM <- glmmTMB(site_mean_density ~ 0+pre_post + year_decade + outplant + (1| site), family = tweedie(link = "log"), data = Fig3_glm)

#tweedie handles the 0s in the dataset, and can handle the random factor and the unbalanced survey design
plot(simulateResiduals(Fig3_model_GLM))
summary(Fig3_model_GLM) #have to exp to interpret 
exp(0.66322) #back transform the estimate for outplant_yes = 1.941032 1.94x higher density at outplant sites
exp(0.25386) #back transform the estimate for decade = 1.288991 abs per m2 per decade growth at non-outplant sites

#test site as main effect for better slope estimates!
Fig3_model_GLM <- glmmTMB(site_mean_density ~  year_decade + site, family = tweedie(link = "log"), data = Fig3_glm)
plot(simulateResiduals(Fig3_model_GLM))
summary(Fig3_model_GLM) 
# Biggest question is don't I then want to calculate the slopes using this distribution not lm as done for the Fig 3C, so how do I do this?

#Isa model
Fig3_model_GLM <- glmmTMB(site_mean_density ~ outplant + year_decade + pre_post + outplant*year_decade + outplant*pre_post + year_decade*pre_post + (1| site), family = tweedie(link = "log"), data = Fig3_glm)
plot(simulateResiduals(Fig3_model_GLM))
summary(Fig3_model_GLM) #have to exp to interpret

