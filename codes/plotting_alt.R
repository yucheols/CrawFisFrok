######  plot model output

# clear the working environment
rm(list = ls(all.names = T))
gc()

# load packages
library(terra)
library(dplyr)
library(sf)
library(ENMwrap)
library(tidyterra)
library(ggplot2)


### load polygons
poly_cropped <- st_read('shp/us_poly_cropped.shp')
us_states_crop <- st_read('shp/us_states_cropped_tigris.shp')


###  mask current layer 
# load current model predictions
cfis_oco_pred <- rast('outputs/preds/crawfisfrok_ocomodel_pred.tif')
print(cfis_oco_pred)

# load occurrence points
occs <- read.csv('occs/cfis_thinned.csv') %>% dplyr::select(-1)
head(occs)

# create 300km buffer around occurrence points
buff <- buff_maker(occs_list = list(occs), envs = raster::raster(cfis_oco_pred), buff_dist = 300000)
plot(buff[[1]])

# mask current layer
cur_masked <- mask(cfis_oco_pred, buff[[1]])
plot(cur_masked)

### stack preds
# load lgm model
cfis_lgm <- rast('outputs/preds/cfis_LGM_pred.tif')

# stack preds
preds <- c(cfis_lgm, cur_masked)
names(preds) = c('LGM', 'Current')


### prepare background polygon
# light grey land background for current panel only
poly_current_bg <- poly_cropped %>% mutate(lyr = 'Current')


###  plot
ggplot() +
  geom_sf(data = poly_current_bg, color = NA, fill = 'grey95') +
  geom_spatraster(data = preds, maxcell = 100000) +
  facet_wrap(~factor(lyr, levels = c('LGM', 'Current')), ncol = 1, nrow = 2) +
  coord_sf(expand = F, datum = st_crs(4326), default_crs = st_crs(4326), label_axes = list(bottom = 'E', left = 'N')) +
  scale_x_continuous(breaks = seq(-108, -79, by = 7)) +
  scale_y_continuous(breaks = seq(20, 50, by = 5)) +
  scale_fill_gradientn(colors = rev(as.vector(pals::ocean.thermal(1000))), na.value = NA, name = 'Suitability', breaks = c(0.1, 0.9), labels = c(0.1, 0.9)) +
  xlab('Longitude (°)') + ylab('Latitude (°)') +
  geom_sf(data = poly_cropped, color = 'darkgrey', linewidth = 0.5, fill = NA) +
  geom_sf(data = us_states_crop, color = 'darkgrey', linewidth = 0.5, fill = NA) +
  theme_bw() +
  theme(strip.text = element_text(size = 14),
        legend.title = element_text(size = 14, face = 'bold', margin = margin(b = 10, r = 10)),
        legend.text = element_text(size = 12),
        legend.position = 'top',
        axis.title = element_text(size = 14, face = 'bold'),
        axis.title.x = element_text(margin = margin(t = 15)),
        axis.title.y = element_text(margin = margin(r = 15)),
        axis.text = element_text(size = 12))

# export
ggsave('outputs/plots/preds_output_reorder.png', width = 10, height = 25, dpi = 600, units = 'cm')
