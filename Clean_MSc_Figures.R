# 0a. Header & Metadata ----------------------------------------------------
# Title: [MSc / Figures / Clean]
# Author: [Carter Burtlake]
# Date: [2026-11-24]
# Purpose: [generates the figures for thesis chapter 2]

# 0b. Setup & Libraries ----------------------------------------------------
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
library(ggnewscale) #to ensure we can have multiple fill layers in the distance from outplant map

# 1. Fig 1: Map -----------------------------------------------
coords <- read.csv("data-processed/coords.csv") #read in processed data from MSc_data script

####Unify sites surveyed at the same location by different groups: IDENTIFY POTENTIALLY MATCHING SITES WITHIN 200 METRES ACCOUNTING FOR LAND BARRIERS####

# Disclaimer, I relied on chatGPT for lots of the code in this section of my thesis. I verified every component, but was unfamiliar with any and all of this syntax prior to the use of AI

# Load shapefile 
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
#151 observations match coords - great!

#get coordinates into meters
# Project site observations
coords_projected <- coords_clean %>%
  st_transform(32610)

# Project coastline / land polygon
hakai_projected <- hakai_map %>%
  st_transform(32610)

# Combine land polygons into one geometry
land_union <- st_union(hakai_projected)

#Identify sites that exist within 230 m of one another (roughly the size of wizard N island)
nearby_sites <- st_is_within_distance(
  coords_projected,
  coords_projected,
  dist = 230) #This is roughly the size of wizard north and also happens to be the size where sites that are named differently start to be included in the same site df 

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
    source_2 = coords_clean$source[match])

#calculate distance between each pair (this adds to the existing nearby_pairs df and calculates the distance between the sites)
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

#For sites that are considered as "paired" draw the lines between them so we can see how much land they cross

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
  
#First calculate how much of the line created above crosses land
 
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
  
#set a preliminary amount of acceptable land to cross (less than 5m its still considered the same site!)
  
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

#Isolate for sites that might be the same vs those that are certainly different

same_side_sites <- nearby_pairs %>%
  filter(same_side == TRUE) %>%
  arrange(distance_m)

opposite_side_sites <- nearby_pairs %>% 
  filter(same_side == FALSE) %>%
  arrange(distance_m)
#notice this doesnt work too well. Many of these sites are the same site despite so much land overlap...

#review where we are at
# Number of nearby pairs
cat("Total pairs within 230 m:", nrow(nearby_pairs), "\n")

# Number of potentially matching pairs
cat("Potentially matching pairs:", nrow(same_side_sites), "\n") #81 potentially the same sites

# Number of pairs separated by land
cat("Pairs crossing land:", nrow(opposite_side_sites), "\n") #41 apparently not the same site, but many still are its just they intersect with lots of rock...

# View tables (commented out for script running)
#View(same_side_sites)
#View(opposite_side_sites)

#Tinker with what we've got!
##moving same source pairs to opposite_side_sites df
# Identify pairs surveyed by the same source
same_source_pairs <- same_side_sites %>%
  filter(source_1 == source_2) # all of these besides wizard represent different sites

# Remove these pairs from same_side_sites (should remove 3 of the 4 observations as referenced in same source pair)
same_side_sites <- same_side_sites %>%
  filter(
    source_1 != source_2 |
      grepl("wizard_islet_annual", site_1) |
      grepl("wizard_islet_annual", site_2))
#Worked! wizard stays as same size but others go to opposite sites

# Add them to opposite_side_sites (should add 3 sites - but it adds the wizard site...)
opposite_side_sites <- bind_rows(
  opposite_side_sites,
  same_source_pairs) %>%
  arrange(distance_m)

#lets manually remove that wizard site and others I can't code out
##manually move sites arranged as different to same that have gps locations too close to land such that the code above assesses them as "oppposite" despite having similar aspect and being of different source origins

# Identify sites of problem to manually return to the "same site" df
manual_assessment <- opposite_side_sites %>%
  filter((site_1 == "taylor_rock") & #keeps JW taylor annual separate from other sites
           !(grepl("annual", site_1) | grepl("annual", site_2)) & 
           (source_1 != source_2) |
           (grepl("prasiola", site_1) | grepl("prasiola", site_2)) & #these both represent kiixin
           !(grepl("second_beach_south", site_1) | grepl("second_beach_south", site_2)) |
           (grepl("swiss", site_1) | grepl("swiss", site_2)) | #all swiss sites are same
           (grepl("ship", site_1) | grepl("ship", site_2)) | #ship island gets pulled as same as bourd
           (grepl("grappler", site_1) | grepl("grappler", site_2)) | #anything saying grappler is the same one of the gps points just intersects land
           (grepl("north_helby_rock", site_1) | grepl("north_helby_rock", site_2)) | #same with north helby rock
           (grepl("ed_king", site_1) | grepl("ed_king", site_2)) & #gps just on rocks
           (grepl("edward_king_se", site_1) | grepl("edward_king_se", site_2)))

#remove from opposite site df (should go down 13 sites)
opposite_side_sites <- opposite_side_sites %>%
  anti_join(
    manual_assessment %>%
      dplyr::select(pair, match),
    by = c("pair", "match"))

#add the sites pulled manually from the opposite df into the to same site df
same_side_sites <- bind_rows(
  same_side_sites,
  manual_assessment
) %>%
  distinct(pair, match, .keep_all = TRUE) %>%
  arrange(distance_m)
#CHECK: dodgers and taylor RLS and SC still considered same site here... Fixed later...

# Create a list of all original observations

# Start with every observation in its own group
coords_grouped <- coords_clean %>%
  mutate(
    observation_id = row_number(),
    location_group = observation_id)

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

View(group_check) #somehow this solves dodgers and Taylor issue for RLS SC?

#make code to join all the names of the grouped sites to a single location in the group

#Project coordinates into meters for distance calculations
coords_projected <- coords_grouped %>%
  st_transform(32610)


# Find the most central observed GPS point in each group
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


# Keep track of which sources and original site names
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


#Combine central GPS points with group metadata

coords_consolidated <- central_sites %>%
  rename(
    central_point_source = source
  ) %>%
  left_join(
    site_metadata,
    by = "location_group"
  ) %>%
  st_transform(4326)


#Check results

View(coords_consolidated)

# 6. Order sites by nearest neighbour for mapping (starting at south most site)

# Project coordinates into meters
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

View(site_lookup) #upon review all sites are organized as intended 
#the above code correctly identifies nearby sites (within 230m) -> sees if it intersects a significant amount of land (if so but its a gps mistake that gets manually fixed) -> checks if they are close but surveyed by the same source and therefore distinct sites -> takes the final "same_site" list and groups all sites under a common name (the most central one)

####Match average density to unified site names####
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

#just use 2021-2026 data (past 5 years)
Average_density_2020s <- read.csv("data-processed/all_abalone_density.csv") %>%
  filter(year > 2020) %>%
  filter(site != "new_taylor_island_2022", #remove for now while dont have GPS!
         site != "new_flemming_112_2022",
         site != "taylor_island_2021", #filter these sites out permanently as replaced in 2022
         site != "flemming_112_2021",
         site != "ed_king_?") #site removed for patchy surveying

#join the abalone data with gps, note there should be 354 entries to match all the density scores in that data file
abalone_density_consolidated_coords <- Average_density_2020s %>%
  mutate(
    site_original = site,
    site_match = str_to_lower(str_trim(site))) %>%
  left_join(site_lookup, by = c("site_match" = "original_site_names")) %>%
  mutate(site = coalesce(site_label, site_original)) %>%
  dplyr::select(-site_match, -site_label)%>%
  st_as_sf()

#View(abalone_density_consolidated_coords)
#they match 354 observations so all data points are accounted for with GPS locations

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
#CHECK: We are just missing the updated GPS from DFO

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

#here we go from 95 -> 31 sites but we can be more confident in the averaged information?

####Making map####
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
      option = "magma",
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

#Make a map (weighted average no filter)#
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

#Export map at 1200 DPI
ggsave(
  filename = "figures/MSc/2021-2026_Abalone_Density_Map.png",
  plot = Map_Figure,
  width = 20,
  height = 18,
  units = "cm",
  dpi = 1200,
  bg = "white")


#Make a map (weighted average with filter)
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

#Export map at 1200 DPI
ggsave(
  filename = "figures/MSc/2021-2026_Abalone_Density_Map_Filtered.png",
  plot = Map_Figure_Filtered,
  width = 20,
  height = 18,
  units = "cm",
  dpi = 1200,
  bg = "white")

####Map of distance from outplant site via water (non-filtered)####
#Transform data to UTM Zone 10N 

sites <- st_transform(Overall_Site_Average_Density, 26910) %>%
  st_cast("POINT")
land <- st_transform(hakai_map, 26910)

#extract site coordinates
table(st_geometry_type(sites))

outplants <- sites %>%
  filter(outplant == "yes")

#Create a 100 m raster covering the map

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

#Identify land and water cells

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

#Create water-only movement network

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

#Create coordinates for all water cells 

water_cells <- which(!is.na(water_raster[]))

water_cell_coordinates <- xyFromCell(
  water_raster,
  water_cells
)

#Snap outplant locations to nearest water cells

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

#Calculate water-route distance from each outplant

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

#Find the shortest water route to ANY outplant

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

#Snap monitoring sites to nearest water cells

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

#Extract water-route distances at monitoring sites

sites$distance_km <- extract(
  water_distance_raster,
  site_coordinates_snapped
) / 1000

#Reproject distance raster for plotting

water_distance_raster_ll <- projectRaster(
  water_distance_raster,
  crs = CRS("+proj=longlat +datum=WGS84 +no_defs"),
  method = "ngb"
)

#Convert distance raster to dataframe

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

#Check snapping distances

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

#Map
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
  ggnewscale::new_scale_fill() +
  # Monitoring sites
  geom_sf(
    data = sites,
    aes(
      fill = site_mean_density,
      shape = outplant,
      colour = outplant
    ),
    size = 3,
    stroke = 0.9,
    alpha = 1
  ) +
  
  # Density fill scale
  scale_fill_viridis_c(
    option = "magma",
    name = "Abalone density",
    na.value = "white"
  ) +
  
  # Outplant shapes
  scale_shape_manual(
    values = c(
      "yes" = 23,  # Triangle
      "no" = 21    # Circle
    ),
    name = "Outplant",
    breaks = c("yes", "no"),
    labels = c("Yes", "No")
  ) +
  
  # Outplant border colours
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



####Map of distance from outplant site via water (filtered)####
#Transform data to UTM Zone 10N 

sites <- st_transform(Overall_Site_Average_Density_Filtered, 26910) %>%
  st_cast("POINT")
land <- st_transform(hakai_map, 26910)

#extract site coordinates
table(st_geometry_type(sites))

outplants <- sites %>%
  filter(outplant == "yes")

#Create a 100 m raster covering the map

map_extent <- st_as_sfc(st_bbox(c(
  xmin = -125.26,
  xmax = -125,
  ymin = 48.79,
  ymax = 48.96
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

#Identify land and water cells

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

#Create water-only movement network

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

#Create coordinates for all water cells 

water_cells <- which(!is.na(water_raster[]))

water_cell_coordinates <- xyFromCell(
  water_raster,
  water_cells
)

#Snap outplant locations to nearest water cells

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

#Calculate water-route distance from each outplant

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

#Find the shortest water route to ANY outplant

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

#Snap monitoring sites to nearest water cells

site_coordinates_original <- st_coordinates(sites)

#these should return 31 (or the number of sites in the sites df)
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

#Extract water-route distances at monitoring sites

sites$distance_km <- extract(
  water_distance_raster,
  site_coordinates_snapped
) / 1000

#Reproject distance raster for plotting

water_distance_raster_ll <- projectRaster(
  water_distance_raster,
  crs = CRS("+proj=longlat +datum=WGS84 +no_defs"),
  method = "ngb"
)

#Convert distance raster to dataframe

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

#Check snapping distances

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
      xmin = -125.26,
      xmax = -125,
      ymin = 48.79,
      ymax = 48.96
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


# Map
Distance_Map_Water_Filtered <- ggplot() +
  
  # Water-distance surface
  geom_raster(
    data = water_distance_points,
    aes(
      x = x,
      y = y,
      fill = distance_km
    )
  ) +
  
  # Water-distance colour scale
  scale_fill_viridis_c(
    option = "mako",
    direction = -1,
    name = "Distance to\nnearest outplant (km)",
    guide = guide_colorbar(
      title.position = "top",
      title.hjust = 0.5,
      direction = "horizontal",
      barwidth = grid::unit(8, "cm"),
      barheight = grid::unit(0.5, "cm"),
      order = 3
    )
  ) +
  
  # Land overlay
  geom_sf(
    data = land,
    fill = "white",
    colour = "grey55",
    linewidth = 0.15
  ) +
  
  # Separate fill scale for abalone density
  ggnewscale::new_scale_fill() +
  
  # Non-outplant sites (background)
  geom_sf(
    data = sites %>% filter(outplant == "no"),
    aes(
      fill = site_mean_density,
      shape = outplant,
      colour = outplant
    ),
    size = 3,
    stroke = 1,
    alpha = 1,
    show.legend = c(
      fill = TRUE,
      shape = FALSE,
      colour = FALSE
    )
  ) +
  
  # Outplant sites (foreground)
  geom_sf(
    data = sites %>% filter(outplant == "yes"),
    aes(
      fill = site_mean_density,
      shape = outplant,
      colour = outplant
    ),
    size = 3,
    stroke = 1,
    alpha = 1,
    show.legend = c(
      fill = TRUE,
      shape = FALSE,
      colour = FALSE
    )
  ) +
  
  # Separate legend-only points
  geom_point(
    data = data.frame(
      x = c(
        as.numeric(map_bounds["xmin"]) - 1000,
        as.numeric(map_bounds["xmin"]) - 1000
      ),
      y = c(
        as.numeric(map_bounds["ymin"]) - 1000,
        as.numeric(map_bounds["ymin"]) - 1000
      ),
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
  
  # Abalone density colour scale
  viridis::scale_fill_viridis(
    option = "mako",
    direction = 1,
    name = expression("Abalone density (" * m^-2 * ")")
  ) +
  
  # Map boundaries
  coord_sf(
    crs = st_crs(26910),
    default_crs = st_crs(26910),
    xlim = c(map_bounds["xmin"], map_bounds["xmax"]),
    ylim = c(map_bounds["ymin"], map_bounds["ymax"]),
    expand = FALSE
  ) +
  
  # Legend labels
  labs(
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
    fill = guide_colorbar(
      title.position = "top",
      title.hjust = 0.5,
      direction = "horizontal",
      barwidth = grid::unit(8, "cm"),
      barheight = grid::unit(0.5, "cm"),
      order = 2
    ),
    
    shape = guide_legend(
      title.position = "top",
      title.hjust = 0.5,
      label.position = "right",
      direction = "horizontal",
      nrow = 1,
      order = 1,
      override.aes = list(
        colour = c("#CD64B5FF", "grey65"),
        fill = NA,
        shape = c(23, 21),
        alpha = 1,
        size = 3,
        stroke = 1
      )
    )
  ) +
  
  # Themes
  theme_bw() +
  theme(
    panel.background = element_rect(fill = "white"),
    panel.grid.major = element_blank(),
    panel.border = element_rect(
      fill = NA,
      colour = "grey55"
    ),
    axis.title = element_blank(),
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    axis.ticks.length = grid::unit(0, "pt"),
    
    plot.margin = grid::unit(c(0, 0, 0, 0), "mm"),
    
    legend.background = element_rect(
      color = NA,
      fill = "white"
    ),
    
    legend.key = element_rect(
      color = "white",
      fill = "white"
    ),
    
    legend.key.size = grid::unit(1.2, "lines"),
    
    legend.text = element_text(
      size = 8,
      color = "black"
    ),
    
    legend.title = element_text(
      size = 24,
      color = "black"
    ),
    
    legend.position = "right",
    legend.direction = "vertical",
    legend.box = "vertical",
    legend.box.just = "center",
    legend.justification = "center",
    
    plot.background = element_rect(
      color = "white",
      fill = "white"
    )
  )

Distance_Map_Water_Filtered
# 2. Fig 2: Graphical representation of map -----------------------------------------------

# 3. Fig 3: JW data isolated -----------------------------------------------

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

Fig3_glm <- Fig3_rate %>%
  #filter(method != "perp_belt") %>% #remove annual data for modelling 
  #notice that if you add the filter above you take a lot of the weight out of the non_outplant data that is rich in the annual surveys and this drives a non-significant pattern with the interaction but generates one with year
  mutate(year_decade = (year - mean(year, na.rm = TRUE)) / 10) %>% #attempt to make year continuous for the random sites and see "change per decade or per year"
  mutate(pre_post = case_when(year > 2003 ~ "post",
                              TRUE ~ "pre")) %>%                    #set a pre outplant vs post outplant time period
  mutate(outplant = case_when(site == "taylor_ed_king" ~ "no",
                              site == "aguilar_point" ~ "no",
                              TRUE ~ outplant))

#annual sites
JaneAnnual=Fig3_glm[Fig3_glm$method == "perp_belt", ]

#add factor and make sure Pre/Post is ordered correctly
levels(as.factor(JaneAnnual$pre_post))
JaneAnnual$pre_post=as.factor(JaneAnnual$pre_post)
JaneAnnual$pre_post <- factor(
  JaneAnnual$pre_post,
  levels = c("pre", "post"))

####assess linear relationships for the annual sites####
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
#CHECK: why is the R squared value for pre wizard 0...

#####Model annual sites####
# Keep the two sites and clean factor levels
Model_Data_JW_Annual <- JaneAnnual %>%
  filter(site %in% c("taylor", "wizard"), !is.na(site_mean_density), !is.na(year), !is.na(pre_post)) %>%
  droplevels() %>%
  mutate(site = factor(site, levels = c("taylor", "wizard")), pre_post = factor(pre_post, levels = c("pre", "post")))

# Find the first post year separately for each site
Change_Years <- Model_Data_JW_Annual %>%
  filter(pre_post == "post") %>%
  group_by(site) %>%
  summarise(change_year = min(year), .groups = "drop")

# Center year around the pre/post transition for each site
Model_Data_JW_Annual <- Model_Data_JW_Annual %>%
  left_join(Change_Years, by = "site") %>%
  mutate(year_rel = year - change_year)

# Check numbers of observations
count(Model_Data_JW_Annual, site, pre_post)  ## Taylor missing site recording in 1991 as expected per comms JW

# Fit one model with both intercepts and slopes to differ by site and the relative year to outplanting
Annual_Density_Model <- glmmTMB(site_mean_density ~ site * year_rel *pre_post, family = tweedie(link = "log"), data = Model_Data_JW_Annual)
###CHECK: GET KIERAN TO VERIFY THE INCLUSION OF BOTH TERMS (YEAR REL IS INCLUDED AS IT ENSURES THE MODEL IS INTERPRETTING THE YEARS CORRECTLY OVER THE NUMBER LINE, AND PRE POST LETS US ASSESS WHETHER IT THERE IS AN OUTPLANT EFFECT). Maybe move site to RE?
summary(Annual_Density_Model)

# Model diagnostics
Annual_Density_Model_Residuals <- simulateResiduals(Annual_Density_Model, n = 1000)
plot(Annual_Density_Model_Residuals) ## looks really good
testDispersion(Annual_Density_Model_Residuals)
testZeroInflation(Annual_Density_Model_Residuals)
# Compare pre and post slopes within each site
Annual_JW_Slope_Comparison <- emtrends(Annual_Density_Model, pairwise ~ pre_post | site, var = "year_rel")
Annual_JW_Slope_Comparison
Annual_JW_Slope_Comparison$contrasts
# Estimated pre/post values at the transition year
Annual_JW_Transition_Comparison <- emmeans(Annual_Density_Model, pairwise ~ pre_post | site, at = list(year_rel = 0), type = "response")
Annual_JW_Transition_Comparison
# Create prediction ranges separately for each Site x Pre/Post combination
Annual_JW_Pred_Data <- Model_Data_JW_Annual %>%
  group_by(site, pre_post) %>%
  summarise(year_min = min(year), year_max = max(year), .groups = "drop") %>%
  rowwise() %>%
  mutate(year = list(seq(year_min, year_max, length.out = 100))) %>%
  unnest(year) %>%
  dplyr::select(-year_min, -year_max) %>%
  left_join(Change_Years, by = "site") %>%
  mutate(year_rel = year - change_year, site = factor(site, levels = levels(Model_Data_JW_Annual$site)), pre_post = factor(pre_post, levels = levels(Model_Data_JW_Annual$pre_post)))
# Predict on the model's link scale
Annual_JW_Predictions <- predict(Annual_Density_Model, newdata = Annual_JW_Pred_Data, type = "link", se.fit = TRUE)
# Back-transform predictions and 95% CI to the density scale
Annual_JW_Pred_Data <- Annual_JW_Pred_Data %>%
  mutate(pred = exp(Annual_JW_Predictions$fit), lower = exp(Annual_JW_Predictions$fit - 1.96 * Annual_JW_Predictions$se.fit), upper = exp(Annual_JW_Predictions$fit + 1.96 * Annual_JW_Predictions$se.fit))
# View the actual predicted dataset
Annual_JW_Pred_Data

# Plot raw data + model predictions + 95% CI
SARA_Line <- data.frame(site = unique(Model_Data_JW_Annual$site), x = 2003, xend = 2003, y = 0, yend = 1.2, label_y = 1.2)
#add when the species was SARA listed as threatened
Harvest_Line <- data.frame(site = unique(Model_Data_JW_Annual$site), x = 1990, xend = 1990, y = 0, yend = 1.2, label_y = 1.2)
#add when the species was prohibitted from harvest
Annual_JW_Density_Figure <- ggplot() +
  geom_ribbon(data = Annual_JW_Pred_Data, aes(x = year, ymin = lower, ymax = upper, fill = pre_post), alpha = 0.20, colour = NA) +
  geom_line(data = Annual_JW_Pred_Data, aes(x = year, y = pred, colour = pre_post), linewidth = 1.1) +
  geom_point(data = Model_Data_JW_Annual, aes(x = year, y = site_mean_density, colour = pre_post), size = 2.5, alpha = 0.75) +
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
Annual_JW_Density_Figure

#can include simulated data based of the model, but I don't think that is necessary

## Summary
LinearRegression_JanesAnnual ## initial linear model
Annual_JW_Density_Figure ## raw data with CI calculated using predict function

##JW Random data ----------
#main outplant sites df
JaneRandom=Fig3_glm[Fig3_glm$method == "par_quad", ]
hist(JaneRandom$site_mean_density)
JaneRandom$year=as.factor(JaneRandom$year)

#assign outplant levels as factor for graphing and more useful model comparisons
#NOTE IF YOU SHIFT THIS THE MODEL OUTPUT FOR YEAR CHANGES AS THE INTERCEPT EITHER COMPARES NON-OUTPLANTS ACROSS YEARS OR OUTPLANTS ACROSS YEARS
#if you dont run this code the model reports a significant -ve decline in density at non-outplant sites in 2007 relative to 1988. If you do it reports a significant +ve increase in density at outplant sites in 2022 relative to 1988 (despite the average effect being non-significant / no change across all years)
JaneRandom<- JaneRandom %>%
  mutate(outplant = factor(outplant, levels = c("yes", "no")))

#make df without annual but with medium outplant sites
medium_outplant_JW <- Fig3_rate %>%
  #filter(method != "perp_belt") %>% #remove annual data for modelling 
  #notice that if you add the filter above you take a lot of the weight out of the non_outplant data that is rich in the annual surveys and this drives a non-significant pattern with the interaction but generates one with year
  mutate(year_decade = (year - mean(year, na.rm = TRUE)) / 10) %>% #attempt to make year continuous and see "change per decade"
  mutate(pre_post = case_when(year > 2003 ~ "post",
                              TRUE ~ "pre")) %>%
  filter(method == "par_quad")

#assign year as factor 
medium_outplant_JW$year=as.factor(medium_outplant_JW$year)

#assign outplant levels as factor for graphing
medium_outplant_JW<- medium_outplant_JW %>%
  mutate(outplant = factor(outplant, levels = c("yes", "no")))

####model year as factor based off main outplants####
Main_JaneRandom_Model <- glmmTMB(site_mean_density ~ as.factor(year)*outplant+ (1| site), family = tweedie(link = "log"), data = JaneRandom)
plot(simulateResiduals(Main_JaneRandom_Model)) #looks good
summary(Main_JaneRandom_Model) #looks to be an effect of recent years with +ve abalone density

## testing the quality of the model
Main_Jane_Residuals <- simulateResiduals(Main_JaneRandom_Model, n = 1000)
plot(Main_Jane_Residuals)
testDispersion(Main_Jane_Residuals)
testZeroInflation(Main_Jane_Residuals)

## lets generate a plot to visually see this effect
# generate synthetic dataset from fitted model to get summary stats (and report error accurately)
set.seed(123)
Jane_Sim1 <- simulate(Main_JaneRandom_Model, nsim = 1)
JaneRandom$simulated_density <- Jane_Sim1$sim_1

# Check that observed and simulated data sets have the same number of values
nrow(JaneRandom)
length(JaneRandom$simulated_density) #both 80

# Compare observed and simulated values
Jane_Sim_ttest <- t.test(JaneRandom$site_mean_density, JaneRandom$simulated_density, paired = TRUE)
Jane_Sim_ttest ## no sig difference between raw and predicted data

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
Main_JaneRanom_Emmeans <- emmeans(Main_JaneRandom_Model, ~ outplant | year, type = "response")
Jane_Pred1 <- as.data.frame(Main_JaneRanom_Emmeans)
Jane_Pred1
Jane_Contrasts1 <- pairs(Main_JaneRanom_Emmeans, adjust = "holm")
Jane_Contrasts1 ## 2022 is sign different, while all other years aren't

Main_JaneRanom_Emmeans_year <- emmeans(Main_JaneRandom_Model, ~ year | outplant, type = "response")
Main_Jane_Year_Contrasts <- pairs(Main_JaneRanom_Emmeans_year, adjust = "tukey")
Main_Jane_Year_Contrasts ## this looks at within outplant status 

Main_Jane_Pred_Figure <- ggplot() +
  geom_point(data = JaneRandom, aes(x = year, y = site_mean_density, colour = outplant), position = position_jitterdodge(jitter.width = 0.08, dodge.width = 0.35, reverse =TRUE), size = 2, alpha = 0.45) +
  geom_errorbar(data = Jane_Pred1, aes(x = year, ymin = asymp.LCL, ymax = asymp.UCL, colour = outplant, group = outplant), position = position_dodge(width = 0.35, reverse = FALSE), width = 0.12, linewidth = 0.7) +
  geom_point(data = Jane_Pred1, aes(x = year, y = response, colour = outplant, group = outplant), position = position_dodge(width = 0.35, reverse = FALSE), size = 3) +
  scale_colour_manual(values = c("no" = "grey60", "yes" = "#CD64B5"), labels = c("no" = "Non-outplant", "yes" = "Outplant")) +
  #guides(color = guide_legend(reverse = TRUE)) + #reverse legend to get yes on top
  labs(x = "Year", y = expression("Abalone density (" * m^-2 * ")"), colour = "") +
  theme_classic() +
  theme(axis.text = element_text(size = 10), axis.title = element_text(size = 11), legend.position = "bottom")
Main_Jane_Pred_Figure
#seems like we cant lump pre/post into a category as the 2007 data would average the 2022 data. 
#lets look at this with all ("medium") outplanting sites

####model year as factor based off medium outplants####
Medium_JaneRandom_Model <- glmmTMB(site_mean_density ~ as.factor(year)*outplant+ (1| site), family = tweedie(link = "log"), data = medium_outplant_JW)
plot(simulateResiduals(Medium_JaneRandom_Model)) #looks good
summary(Medium_JaneRandom_Model) #nothing of interest

## testing the quality of the model
Medium_Jane_Residuals <- simulateResiduals(Medium_JaneRandom_Model, n = 1000)
plot(Medium_Jane_Residuals)
testDispersion(Medium_Jane_Residuals)
testZeroInflation(Medium_Jane_Residuals)

## lets generate a plot to visually see this effect
# generate synthetic dataset from fitted model to get summary stats (and report error accurately)
set.seed(123)
Jane_Sim2 <- simulate(Medium_JaneRandom_Model, nsim = 1)
medium_outplant_JW$simulated_density <- Jane_Sim2$sim_1

# Check that observed and simulated data sets have the same number of values
nrow(medium_outplant_JW)
length(medium_outplant_JW$simulated_density) #both 80

# Compare observed and simulated values
Jane_Sim_ttest2 <- t.test(medium_outplant_JW$site_mean_density, medium_outplant_JW$simulated_density, paired = TRUE)
Jane_Sim_ttest2 ## no sig difference between raw and predicted data

## let's plot it
Jane_DataPredict2 <- medium_outplant_JW %>%
  mutate(observation = row_number()) %>%
  dplyr::select(observation, year, outplant, site_mean_density, simulated_density) %>%
  pivot_longer(cols = c(site_mean_density, simulated_density), names_to = "type", values_to = "density") %>%
  mutate(type = recode(type, site_mean_density = "Observed", simulated_density = "Simulated"))

Jane_Observed_Simulated_Plot2 <- ggplot(Jane_DataPredict2, aes(x = observation, y = density, colour = type)) +
  geom_point(size = 2, shape = 1) +
  scale_colour_manual(values = c("Observed" = "red", "Simulated" = "black")) +
  theme_classic() +
  theme(legend.position = "top", legend.title = element_blank(), legend.text = element_text(size = 13, colour = "black"), axis.text = element_text(colour = "black"), text = element_text(size = 15, colour = "black")) +
  labs(x = "Observation", y = expression("Abalone density (" * m^-2 * ")"))
Jane_Observed_Simulated_Plot

## running stats on this data
Medium_JaneRanom_Emmeans <- emmeans(Medium_JaneRandom_Model, ~ outplant | year, type = "response")
Jane_Pred2 <- as.data.frame(Medium_JaneRanom_Emmeans)%>%
  mutate(outplant = factor(outplant, levels = c("yes", "no")))
Jane_Pred2
Jane_Contrasts2 <- pairs(Medium_JaneRanom_Emmeans, adjust = "holm")
Jane_Contrasts2 ## 2022 is sign different, while all other years aren't. Maybe moderate evidence for a -ve effect in 1994 at outplant = yes sites

Medium_JaneRanom_Emmeans_year <- emmeans(Medium_JaneRandom_Model, ~ year | outplant, type = "response")
Medium_Jane_Year_Contrasts <- pairs(Medium_JaneRanom_Emmeans_year, adjust = "tukey")
Medium_Jane_Year_Contrasts ## this looks at within outplant status 

Medium_Jane_Pred_Figure <- ggplot() +
  geom_point(data = medium_outplant_JW, aes(x = year, y = site_mean_density, colour = outplant), position = position_jitterdodge(jitter.width = 0.08, dodge.width = 0.35, reverse = TRUE), size = 2, alpha = 0.45) +
  geom_errorbar(data = Jane_Pred2, aes(x = year, ymin = asymp.LCL, ymax = asymp.UCL, colour = outplant, group = outplant), position = position_dodge(width = 0.35, reverse = FALSE), width = 0.12, linewidth = 0.7) +
  geom_point(data = Jane_Pred2, aes(x = year, y = response, colour = outplant, group = outplant), position = position_dodge(width = 0.35, reverse = FALSE), size = 3) +
  scale_colour_manual(values = c("no" = "grey60", "yes" = "#CD64B5"), labels = c("no" = "Non-outplant", "yes" = "Outplant")) +
  #guides(color = guide_legend(reverse = TRUE)) + #reverse legend to get yes on top
  labs(x = "Year", y = expression("Abalone density (" * m^-2 * ")"), colour = "") +
  theme_classic() +
  theme(axis.text = element_text(size = 10), axis.title = element_text(size = 11), legend.position = "bottom")
Medium_Jane_Pred_Figure

####Comparing models to consider rate of recovery####
#IF I WANT TO COMPARE ACROSS SITES I NEED TO HAVE A NUMERICAL YEAR FACTOR THAT IS CENTERED AND CONTINUOUS - Also, to review the rates across sites we need to add a random slope for each site across all x data points i.e., including site and year_centered in the RE
# numeric year and centre it for the model with main outplant sites
JaneRandomYearCentered <- JaneRandom %>%
  mutate(year_num = as.numeric(as.character(year)),
         year_centered = (year_num - min(year_num, na.rm = TRUE)) / 10) #sets intercept as time 1988 (previously had this centered and it showed a nearly significant effect in 2005 for the outplantyes intercept, which would be misleading)
# Fit model: overall effect of outplant status, with site-specific intercepts and slopes
Jane_Site_Model <- glmmTMB(site_mean_density ~ year_centered * outplant + (year_centered | site),
                           family = tweedie(link = "log"),
                           data = JaneRandomYearCentered)
summary(Jane_Site_Model) #output slightly varies with or without year_centered considered as RE, but story of signifigance remains the same

## testing the quality of the model
Jane_Site_Residuals <- simulateResiduals(Jane_Site_Model, n = 1000)
plot(Jane_Site_Residuals) #overall looks ok - good (but not perfect)
testDispersion(Jane_Site_Residuals)
testZeroInflation(Jane_Site_Residuals)

# Fit model: overall effect of outplant status, withOUT site-specific intercepts and slopes
Jane_Site_Model2 <- glmmTMB(site_mean_density ~ year_centered * outplant + (1| site),
                           family = tweedie(link = "log"),
                           data = JaneRandomYearCentered)
summary(Jane_Site_Model2) #output slightly varies with or without year_centered considered as RE, but story of signifigance remains the same

## testing the quality of the model
Jane_Site_Residuals2 <- simulateResiduals(Jane_Site_Model2, n = 1000)
plot(Jane_Site_Residuals2) #overall looks ok - good (but not perfect, similar to RE year_centered)
testDispersion(Jane_Site_Residuals2)
testZeroInflation(Jane_Site_Residuals2)

#lets use AIC testing here to compare all models and see if using the RE year_centered is viable
AIC(Jane_Site_Model, Jane_Site_Model2, Main_JaneRandom_Model)
# df      AIC
# Jane_Site_Model        9 103.6000: with year_centered RE is slightly better fit
# Jane_Site_Model2       7 104.4374
# Main_JaneRandom_Model 11 100.0350: acts as control but not much better fit than continuous year (good sign)

#confirm model fit
performance::check_singularity(Jane_Site_Model) #good

performance::check_model(Jane_Site_Model) #looks good, nothing too concerning

####model year as numeric & continuous based off main outplants####
# Create a continuous prediction sequence for every site (for modelling rates and to obtain summary stats (CI's))
Jane_Site_Pred <- JaneRandomYearCentered %>%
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
  geom_point(data = JaneRandomYearCentered, aes(x = year_num, y = site_mean_density, colour = outplant), size = 2.5, alpha = 0.8) +
  facet_wrap(~site, ncol = 5, 
             labeller = labeller(site = \(x) str_to_title(str_replace_all(x, "_", " ")))) + # edit names
  scale_colour_manual(values = c("yes" = "#CD64B5", "no" = "grey60"),
                      labels = c("yes" = "Outplant", "no" = "Non-outplant")) +
  scale_fill_manual(values = c("yes" = "#CD64B5", "no" = "grey60"),
                    guide = "none") +
  scale_x_continuous(breaks = c(1988, 2007, 2022)) +
  scale_y_continuous(limits = c(-0.2, NA), expand = expansion(mult = c(0, 0.05))) + #set a -0.2 y so points dont get cut off
  labs(x = "Year", y = expression("Abalone density (" * m^-2 * ")"), colour = "") +
  theme_classic() +
  theme(axis.text = element_text(size = 8),
        axis.text.x = element_text(angle = 45, hjust = 1),
        axis.title = element_text(size = 11),
        strip.text = element_text(size = 9),
        legend.position = "right") +
  guides(color = guide_legend(reverse = FALSE)) #reverse legend to get yes on top
Jane_Site_Figure

#save fig
# #ggsave(
#   filename = "figures/MSc/Abalone_Jane_Site_Figure.png",
#   plot = Jane_Site_Figure,
#   width = 20,
#   height = 16,
#   units = "cm",
#   dpi = 900,
#   bg = "white")

####rate calculation####

# Extract fixed effects
fixed_effects <- fixef(Jane_Site_Model)$cond

# Extract site-specific random effects
site_effects <- ranef(Jane_Site_Model)$cond$site

# Extract site-specific slopes
Site_Slopes <- tibble(
  site = rownames(site_effects),
  random_slope = site_effects[, "year_centered"]
) %>%
  left_join(
    JaneRandomYearCentered %>% distinct(site, outplant),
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
  
  # Extract fixed effects
  fixed_effects <- fixef(model)$cond
  
  # Extract site-specific random slopes
  site_effects <- ranef(model)$cond$site
  
  # Identify the non-reference outplant category
  non_reference <- levels(data$outplant)[2]
  
  # Identify the interaction coefficient automatically
  interaction_name <- names(fixed_effects)[
    grepl("year_centered", names(fixed_effects)) &
      grepl("outplant", names(fixed_effects)) &
      grepl(":", names(fixed_effects))
  ]
  
  # Extract interaction estimate
  interaction_effect <- unname(fixed_effects[interaction_name])
  
  # Calculate site-specific slopes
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
          outplant == non_reference,
          interaction_effect,
          0
        )
    )
}

#extract slopes from original model
Site_Slopes <- get_site_slopes(
  Jane_Site_Model,
  JaneRandomYearCentered)

Site_Slopes #why is the grappler random slope -ve? 

#set seed 
set.seed(123)

# Number of bootstrap simulations
B <- 1000

# Simulate new response datasets from the fitted model
Simulated_Data <- simulate(
  Jane_Site_Model,
  nsim = B)

Bootstrap_Slopes <- map_dfr(seq_len(B), function(i) {
  
  # Replace the original response with the simulated response
  Boot_Data <- JaneRandomYearCentered
  Boot_Data$site_mean_density <- Simulated_Data[[i]]
  
  # Refit the original model
  Boot_Model <- tryCatch(
    update(Jane_Site_Model, data = Boot_Data),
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
  aes(x = percent_change, y = reorder(site, percent_change),colour = outplant)) +
  geom_vline(xintercept = 0, linetype = "dashed",colour = "grey50") +
  geom_segment(aes(x = lower_percent, xend = upper_percent, y = reorder(site, percent_change), yend = reorder(site, percent_change)), linewidth = 0.8) +
  geom_point(size = 3) +
  scale_colour_manual(values = c("no" = "grey65", "yes" = "#CD64B5FF"),
    labels = c("no" = "Non-outplant", "yes" = "Outplant")) +
  guides(color = guide_legend(reverse = FALSE)) + #reverse legend to get yes on top
  labs(x = "Estimated change in density per year (%)", y = "Site", colour = "") +
  scale_y_discrete(labels = \(x) str_to_title(str_replace_all(x, "_", " ")))+
  theme_classic()
#CI's are too large to detect which is unsurprising given the limitted temporal data, notice even if we shift to the medium outplant dataset we dont increase observations so this wont fix that...

#check boot straps of all sites (notice outplants have the only real discrepancy)
Bootstrap_Slopes <- Bootstrap_Slopes %>%
  group_by(site) %>%
  mutate(site_mean_slope = mean(slope, na.rm = TRUE)) %>%
  ungroup() %>%
  mutate(site = fct_reorder(site, site_mean_slope, .desc = TRUE)) #reorder names so that most +ve values appear first

Bootstrap_Slopes %>%
  ggplot(aes(x = slope, fill = outplant)) +
  geom_density(alpha = 0.4) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  facet_wrap(~site, scales = "free_y",
             labeller = labeller(site = \(x) str_to_title(str_replace_all(x, "_", " ")))) + # edit names) +
  theme_classic() +
  scale_fill_manual(values = c("yes" = "#CD64B5FF",  # Outplant sites
                               "no" = "grey65"),       # Non-outplant sites
                    labels = c("yes" = "Outplant", "no" = "Non-outplant"))+
  guides(fill = guide_legend(reverse = FALSE)) + #reverse legend to get yes first
  labs(x = "Site-specific temporal slope (log-density scale)", y = "Bootstrap density", fill = "")+
  theme(legend.position = "bottom")
#This fig explains why the CIs all overlap with 0. Sample size too small for the simulated data to generate smaller CIs

#now make a grouped forest plot rather than a by site comparison
Group_Slopes <- emtrends(
  Jane_Site_Model,
  specs = ~ outplant,
  var = "year_centered")

summary(Group_Slopes, infer = c(TRUE, TRUE))
Group_Slope_CI <- as.data.frame(confint(Group_Slopes)) #make df to call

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
    colour = outplant)) + geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
  geom_segment(aes(x = lower_percent, xend = upper_percent, yend = outplant), linewidth = 1) +
  geom_point(size = 4) +
  scale_colour_manual(values = c("Non-outplant" = "grey65", "Outplant" = "#CD64B5FF")) +
  labs(x = "Estimated rate of change in density per year (%)", y = NULL, colour = "Site group") +
  theme_classic() +
  theme(legend.position = "none")
