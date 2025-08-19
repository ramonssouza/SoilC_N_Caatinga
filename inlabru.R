# --- 1. Setup and Data Loading ---

# Clear environment, garbage collection, and close graphics devices if open
rm(list = ls(all = TRUE))
gc()
if (length(dev.list()) > 0) {
  dev.off()
}

# Set options for high-resolution plots (Optional, for higher quality output)
# options(vsc.dev.args = list(width = 1500, height = 1500, pointsize = 12, res = 300))

# Set working directory (Use forward slashes or double backslashes)
# Good practice:  Use relative paths whenever possible.  This makes your code more portable.
# Assuming your project structure is consistent, you might do something like this:
# setwd(here::here()) # Requires the 'here' package. This sets the WD to the project root.
setwd("G:/Meu Drive/1-Projetos/Artigo2-tese")  # Keep this if the above isn't feasible.

# Load required packages (using pacman for efficient package management)
if (!require(pacman)) install.packages("pacman")
pacman::p_load(dplyr, sf, rsample, terra, INLA, inlabru, ggplot2, patchwork,
               car, leaflet, viridis, bestNormalize, nortest, metrica, collinear, e1071)

# Set seed for reproducibility
set.seed(42)

# Read shapefiles.  More descriptive variable names:
caatinga_boundary <- st_read("./vectors/caatinga_wgs84.shp")
mask <- st_read("./vectors/caatinga_mask.shp")

# Define the variable of interest (more descriptive name)
target_variable <- "C"  # Soil property (Carbon)

# Read the soil database shapefile. More descriptive variable name.
soil_data <- st_read(paste0("./vectors/soils_database_", target_variable, ".shp"))

# --- 2. Data Preprocessing ---

# Filter data and summarize by geometry
soil_data <- soil_data %>%
  dplyr::filter(UD == 0) %>%
  dplyr::group_by(geometry) %>%
  dplyr::summarize(!!target_variable := mean(.data[[target_variable]], na.rm = TRUE)) # Use := for dynamic names

# Add coordinate columns
soil_data$long <- st_coordinates(soil_data)[, "X"]
soil_data$lat <- st_coordinates(soil_data)[, "Y"]

# Outlier removal using Z-Score
soil_data <- soil_data %>%
  mutate(z_score = scale(.data[[target_variable]])[,1]) %>% # Use scale() - more concise
  filter(abs(z_score) <= 3) %>%
  select(-z_score)

# Initial data summaries and histogram (before transformation)
summary(soil_data[[target_variable]])

ggplot(soil_data, aes(x = .data[[target_variable]])) +
  geom_histogram(bins = 30, fill = "skyblue", color = "black", alpha = 0.7) +  # Use bins=30
  labs(title = paste("Histogram of", target_variable, "(Before Transformation)"),
       x = target_variable, y = "Frequency") +
  theme_minimal() +
  theme(plot.title = element_text(hjust = 0.5))

# Data transformation

transformation_object <- bestNormalize(soil_data[[target_variable]], allow_orderNorm = FALSE)
transformation_object

# transformation_object <- yeojohnson(soil_data[[target_variable]])
# transformation_object


soil_data[[target_variable]] <-  predict(transformation_object)  # Apply the transformation


# Summary and histogram after transformation
summary(soil_data[[target_variable]])

hist_variable_plot <- ggplot(soil_data, aes(x = .data[[target_variable]])) +
  geom_histogram(bins = 30, fill = "darkred", color = "black", alpha = 0.7) +
  labs(title = paste("Histogram of", target_variable, "(After Transformation)"),
       x = target_variable, y = "Frequency") +
  theme_minimal(base_size = 14) +  # Increase base font size for all elements
  theme(
    plot.title = element_text(hjust = 0.5, size = 18, face = "bold"), # Larger, bold title
    axis.title.x = element_text(size = 16),  # Larger x-axis label
    axis.title.y = element_text(size = 16),  # Larger y-axis label
    axis.text.x = element_text(size = 14),   # Larger x-axis tick labels
    axis.text.y = element_text(size = 14)    # Larger y-axis tick labels
)

print(hist_variable_plot)

ggsave(paste0(target_variable, "_histogram_plot.tiff"), hist_variable_plot, width = 8, height = 6, dpi = 600)

# --- 3. Raster Processing ---

# Load raster stacks (more descriptive names)
covariate_raster <- terra::rast("./rasters/stack.tif")
covariate_raster_SSP245_2021_2040 <- terra::rast("./rasters/stack_SSP245_2021_2040.tif")
covariate_raster_SSP245_2041_2060 <- terra::rast("./rasters/stack_SSP245_2041_2060.tif")
covariate_raster_SSP585_2021_2040 <- terra::rast("./rasters/stack_SSP585_2021_2040.tif")
covariate_raster_SSP585_2041_2060 <- terra::rast("./rasters/stack_SSP585_2041_2060.tif")

# # --- 4. Masking ---

# Convert mask to SpatVector and rasterize
mask_vect <- vect(mask)
mask_vect <- terra::project(mask_vect, terra::crs(covariate_raster))  # Reproject if needed.  Usually not.
mask_raster <- terra::rasterize(mask_vect, covariate_raster, 1)
mask_raster <- terra::ifel(is.na(mask_raster), NA, 1)  # 1 = valid, NA = mask
mask_raster <- terra::crop(mask_raster, vect(caatinga_boundary), mask = TRUE)

# Function to process rasters (crop, mask, rename, replace NA)
process_raster <- function(raster_stack, mask_raster, excluded_layers = c("aspect", "eastness", "northness", "convergence", "spi", "cti", "pcurv", "tcurv")) {
  raster_stack <- terra::subset(raster_stack, subset = !names(raster_stack) %in% excluded_layers)
  raster_stack <- terra::crop(raster_stack, vect(caatinga_boundary), mask = TRUE)  # Use caatinga_boundary
  raster_stack <- terra::mask(raster_stack, mask_raster, maskvalues = NA)
  names(raster_stack) <- gsub("-", "_", names(raster_stack)) # Consistent naming
  # raster_stack <- terra::ifel(is.na(raster_stack), 0, raster_stack)
  # raster_stack <- terra::crop(raster_stack, vect(caatinga_boundary), mask = TRUE)  # Use caatinga_boundary
  return(raster_stack)
}

# Apply the processing function to all raster stacks
covariate_raster <- process_raster(covariate_raster, mask_raster)
plot(covariate_raster[[1]])
covariate_raster_SSP245_2021_2040 <- process_raster(covariate_raster_SSP245_2021_2040, mask_raster)
covariate_raster_SSP245_2041_2060 <- process_raster(covariate_raster_SSP245_2041_2060, mask_raster)
covariate_raster_SSP585_2021_2040 <- process_raster(covariate_raster_SSP585_2021_2040, mask_raster)
covariate_raster_SSP585_2041_2060 <- process_raster(covariate_raster_SSP585_2041_2060, mask_raster)

# Extract raster values and combine with data
extracted_values <- terra::extract(covariate_raster, vect(soil_data))
soil_data <- bind_cols(soil_data, extracted_values[, -1])  # Remove ID column

# --- 5. Data Splitting ---

# Split data into training and testing sets
data_split <- initial_split(soil_data, prop = 0.8)
train_data <- training(data_split)
test_data <- testing(data_split)

# --- 6. Data Exploration and Normality Tests ---

# Data dimensions and histograms
cat('Samples training data:', dim(train_data), "\n")
cat('Samples testing data:', dim(test_data), "\n")

hist_train_data_plot <- ggplot(train_data, aes(x = .data[[target_variable]])) +
  geom_histogram(bins = 30, fill = "darkred", color = "black", alpha = 0.7) +
  labs(title = paste("Histogram of", target_variable, "(Training Data, After Transformation)"),
       x = target_variable, y = "Frequency") +
  theme_minimal(base_size = 14) +  # Increase base font size for all elements
  theme(
    plot.title = element_text(hjust = 0.5, size = 18, face = "bold"), # Larger, bold title
    axis.title.x = element_text(size = 16),  # Larger x-axis label
    axis.title.y = element_text(size = 16),  # Larger y-axis label
    axis.text.x = element_text(size = 14),   # Larger x-axis tick labels
    axis.text.y = element_text(size = 14)    # Larger y-axis tick labels
)

summary(train_data[[target_variable]])

ggsave(paste0(target_variable, "_hist_train_data_plot.tiff"), hist_train_data_plot, width = 8, height = 6, dpi = 600)

ggplot(test_data, aes(x = .data[[target_variable]])) +
    geom_histogram(bins = 30, fill = "darkred", color = "black", alpha = 0.7) +
    labs(title = paste("Histogram of", target_variable, "(Testing Data, After Transformation)"),
         x = target_variable, y = "Frequency") +
    theme_minimal() +
    theme(plot.title = element_text(hjust = 0.5)) 

summary(test_data[[target_variable]])

# Function to calculate the coefficient of variation
calculate_cv <- function(x) {
  (sd(x, na.rm = TRUE) / mean(x, na.rm = TRUE)) * 100
}

# Calculate the statistics
# Remove geometry from the target variable and assign it
var_data_df <- train_data[[target_variable]] %>% sf::st_drop_geometry() %>% as.data.frame()
colnames(var_data_df) <- c(target_variable)

# Perform inverse transformation
var_data_df[[target_variable]] <- predict(transformation_object, newdata = var_data_df[[target_variable]], inverse = TRUE)

# Calculate statistics
statistics <- var_data_df %>%
  summarize(
    Count = n(),
    Minimum = min(.data[[target_variable]], na.rm = TRUE),
    First_Quartile = quantile(.data[[target_variable]], 0.25, na.rm = TRUE),
    Median = median(.data[[target_variable]], na.rm = TRUE),
    Third_Quartile = quantile(.data[[target_variable]], 0.75, na.rm = TRUE),
    Maximum = max(.data[[target_variable]], na.rm = TRUE),
    Coefficient_of_Variation = (sd(.data[[target_variable]], na.rm = TRUE) / mean(.data[[target_variable]], na.rm = TRUE)) * 100,
    Skewness = e1071::skewness(.data[[target_variable]], na.rm = TRUE),
    Kurtosis = e1071::kurtosis(.data[[target_variable]], na.rm = TRUE)
  )

print(statistics)

# Save the statistics to a CSV file
write.table(statistics, file = paste0(target_variable, "_detailed_statistics.csv"), row.names = FALSE, dec=',', sep=';')

# Normality tests (Shapiro-Wilk, Kolmogorov-Smirnov, Anderson-Darling)
shapiro_result <- shapiro.test(train_data[[target_variable]])
ks_result <- ks.test(train_data[[target_variable]], "pnorm", mean = mean(train_data[[target_variable]]), sd = sd(train_data[[target_variable]]))
ad_result <- ad.test(train_data[[target_variable]])

print(shapiro_result)
print(ks_result)
print(ad_result)

# Function to check normality based on p-value (reusable)
is_normal <- function(test_result, p_value_threshold = 0.05) {
  return(test_result$p.value > p_value_threshold)
}

# Print normality check (using a function for clarity)
print_normality <- function(shapiro_res, ks_res, ad_res) {
  if (is_normal(shapiro_res) && is_normal(ks_res) && is_normal(ad_res)) {
    cat("The variable follows a normal distribution.\n")
  } else {
    cat("The variable does not follow a normal distribution.\n")
  }
}

print_normality(shapiro_result, ks_result, ad_result)  # Call the function

# --- 7. Covariate Standardization ---

normalize_and_combine_raster <- function(r, d, caatinga, mask, excluded_layers = c("geology", "soil")) {
  # Identificar as camadas a serem normalizadas
  included_layers <- setdiff(names(r), excluded_layers)

  # Calcular média e desvio padrão para 'd'
  stats_df <- d %>% select(all_of(included_layers)) %>%
    st_drop_geometry() %>%
    summarise(across(all_of(included_layers),
                      list(mean = ~mean(.x, na.rm = TRUE),
                           sd = ~sd(.x, na.rm = TRUE))))

  # Extrair média e desvio padrão
  mean_values <- unlist(stats_df[1, grep("_mean$", names(stats_df))])
  names(mean_values) <- gsub("_mean$", "", names(mean_values))

  sd_values <- unlist(stats_df[1, grep("_sd$", names(stats_df))])
  names(sd_values) <- gsub("_sd$", "", names(sd_values))

  # Função para normalizar
  normalize_by_d <- function(x, layer) {
    if (is.na(x)) {
      return(NA)
    } else {
      (x - mean_values[layer]) / sd_values[layer]
    }
  }

  # Subconjunto do raster para normalização
  r_subset <- r[[included_layers]]

  # Aplicar normalização
  r_normalized <- app(r_subset, function(x) {
    mapply(normalize_by_d, x, names(r_subset))
  })

  # Garantir que os nomes das camadas originais sejam mantidos
  names(r_normalized) <- names(r_subset)

  # Converter 'soil' e 'geology' para fatores
  r$soil <- as.factor(r$soil)
  r$geology <- as.factor(r$geology)

  # Combinar as camadas normalizadas e as camadas categóricas
  r_combined <- c(r_normalized, subset(r, c('soil', 'geology')))

  return(r_combined)
}

# Apply the function to all raster stacks
covariate_raster <- normalize_and_combine_raster(covariate_raster, train_data, caatinga, mask) # Use train_data
covariate_raster_SSP245_2021_2040 <- normalize_and_combine_raster(covariate_raster_SSP245_2021_2040, train_data, caatinga, mask) 
covariate_raster_SSP245_2041_2060 <- normalize_and_combine_raster(covariate_raster_SSP245_2041_2060, train_data, caatinga, mask) 
covariate_raster_SSP585_2021_2040 <- normalize_and_combine_raster(covariate_raster_SSP585_2021_2040, train_data, caatinga, mask) 
covariate_raster_SSP585_2041_2060 <- normalize_and_combine_raster(covariate_raster_SSP585_2041_2060, train_data, caatinga, mask)


# --- 8. Prepare Data for INLA ---

# Extract raster values at raster cell locations
raster_coords <- terra::crds(covariate_raster[[1]])
prediction_grid <- terra::extract(covariate_raster, vect(raster_coords))

prediction_grid_SSP245_2021_2040 <- terra::extract(covariate_raster_SSP245_2021_2040, vect(raster_coords))
prediction_grid_SSP245_2041_2060 <- terra::extract(covariate_raster_SSP245_2041_2060, vect(raster_coords))
prediction_grid_SSP585_2021_2040 <- terra::extract(covariate_raster_SSP585_2021_2040, vect(raster_coords))
prediction_grid_SSP585_2041_2060 <- terra::extract(covariate_raster_SSP585_2041_2060, vect(raster_coords))

# Add coordinates and convert to sf object
prediction_grid$long <- raster_coords[, "x"]
prediction_grid$lat <- raster_coords[, "y"]
prediction_grid <- st_as_sf(prediction_grid, coords = c("long", "lat"), crs = st_crs(caatinga_boundary))

prediction_grid_SSP245_2021_2040$long <- raster_coords[, "x"]
prediction_grid_SSP245_2021_2040$lat <- raster_coords[, "y"]
prediction_grid_SSP245_2021_2040 <- st_as_sf(prediction_grid_SSP245_2021_2040, coords = c("long", "lat"), crs = st_crs(caatinga_boundary))

prediction_grid_SSP245_2041_2060$long <- raster_coords[, "x"]
prediction_grid_SSP245_2041_2060$lat <- raster_coords[, "y"]
prediction_grid_SSP245_2041_2060 <- st_as_sf(prediction_grid_SSP245_2041_2060, coords = c("long", "lat"), crs = st_crs(caatinga_boundary))

prediction_grid_SSP585_2021_2040$long <- raster_coords[, "x"]
prediction_grid_SSP585_2021_2040$lat <- raster_coords[, "y"]
prediction_grid_SSP585_2021_2040 <- st_as_sf(prediction_grid_SSP585_2021_2040, coords = c("long", "lat"), crs = st_crs(caatinga_boundary))

prediction_grid_SSP585_2041_2060$long <- raster_coords[, "x"]
prediction_grid_SSP585_2041_2060$lat <- raster_coords[, "y"]
prediction_grid_SSP585_2041_2060 <- st_as_sf(prediction_grid_SSP585_2041_2060, coords = c("long", "lat"), crs = st_crs(caatinga_boundary))

# --- 9. Collinearity Reduction ---

excluded_layers <- c("geology", "soil")
included_layers <- setdiff(names(covariate_raster), excluded_layers)

# Prepare data for collinearity analysis
train_data_included <- train_data %>%
  st_drop_geometry() %>%
  select(all_of(included_layers))

train_data_normalized <- train_data_included %>%
  mutate(across(everything(), ~ (.-mean(., na.rm = TRUE))/sd(., na.rm = TRUE)))

train_data_normalized[[target_variable]] <- train_data[[target_variable]]


selected_covariates <- collinear(
    max_vif = 5,
    df = train_data_normalized,
    response = target_variable,
    predictors = names(train_data_normalized),
    preference_order = c("bio1", "slope") # Adjust as needed
)

print(selected_covariates) # Display selected variables

# Select variables based on collinearity analysis
train_data_selected <- train_data_normalized %>%
  select(all_of(selected_covariates))

# Recombine data (training data)
train_data <- st_as_sf(cbind(train_data_selected, st_geometry(train_data))) %>%
  bind_cols(train_data %>% select(soil, geology, all_of(target_variable)) %>% st_drop_geometry())

train_data$long <- st_coordinates(train_data)[, "X"]
train_data$lat <- st_coordinates(train_data)[, "Y"]


# --- 10. Create INLA Mesh ---

# Create spatial mesh
mesh_coords <- cbind(train_data$long, train_data$lat)
max_edge <- diff(range(st_coordinates(train_data)[,1])) / (3 * 10)
bound_outer <- diff(range(st_coordinates(train_data)[,1])) / 10

inla_mesh <- inla.mesh.2d(
  loc = mesh_coords,
  boundary = caatinga_boundary,
  max.edge = c(1, 3) * max_edge,
  cutoff = max_edge / 5,
  offset = c(max_edge, bound_outer),
  crs = st_crs(caatinga_boundary)
)

# Save the plot as a TIFF file
tiff(paste0(target_variable, "_INLA_Mesh_Plot.tiff"), width = 9, height = 13, units = "in", res = 600)
# Replot, and make sure the par settings are repeated for the saved graphic.
par(mar = c(0, 0, 0, 0), oma = c(0, 0, 0, 0)) # Repeat the margin settings.
# Replot the graph, ensuring it's captured by the TIFF device.
plot(inla_mesh, asp = 1, main = "INLA Mesh")
points(mesh_coords, col = "red", pch = 20)
# Turn off the TIFF graphics device to finalize saving the file.
dev.off()

# --- 11. INLA Model Specification and Fitting ---

# Define the SPDE model
spde_model <- inla.spde2.matern(mesh = inla_mesh, alpha = 2, constr = TRUE)

# Ensure factors for categorical variables
# train_data$soil <- as.factor(train_data$soil)
# train_data$geology <- as.factor(train_data$geology)
# prediction_grid$soil <- as.factor(prediction_grid$soil)
# prediction_grid$geology <- as.factor(prediction_grid$geology)
# prediction_grid_SSP245_2021_2040$soil <- as.factor(prediction_grid_SSP245_2021_2040$soil)
# prediction_grid_SSP245_2021_2040$geology <- as.factor(prediction_grid_SSP245_2021_2040$geology)
# prediction_grid_SSP245_2041_2060$soil <- as.factor(prediction_grid_SSP245_2041_2060$soil)
# prediction_grid_SSP245_2041_2060$geology <- as.factor(prediction_grid_SSP245_2041_2060$geology)
# prediction_grid_SSP585_2021_2040$soil <- as.factor(prediction_grid_SSP585_2021_2040$soil)
# prediction_grid_SSP585_2021_2040$geology <- as.factor(prediction_grid_SSP585_2021_2040$geology)
# prediction_grid_SSP585_2041_2060$soil <- as.factor(prediction_grid_SSP585_2041_2060$soil)
# prediction_grid_SSP585_2041_2060$geology <- as.factor(prediction_grid_SSP585_2041_2060$geology)

# Define the model formula (using inlabru syntax)
model_formula <- as.formula(paste(target_variable, " ~ ",
                         paste(selected_covariates, collapse = " + "),
                         " + site_spde(main = st_coordinates, model = spde_model)"))

# Fit the model using inlabru (with options for diagnostics and priors)
# Determine the number of threads to use
# num_threads <- parallel::detectCores() - 2 # Leave a couple of cores free.
# if (num_threads < 1) {
#     num_threads <- 1
# }
# bru_options_set(num.threads = num_threads)

inla_model <- bru(
  model_formula,
  family = "gaussian",  # Gaussian likelihood for transformed data
  data = train_data,
  options = list(
    control.compute = list(dic = TRUE, waic = TRUE, cpo = TRUE),
    control.inla = list(strategy = "laplace", int.strategy = "eb"),
    verbose = TRUE # Show INLA output
  )
)

# --- 12. Model Summary and Diagnostics ---

# Summary of results
summary(inla_model)

# Assuming inla_model is defined in your R environment

# Capture the summary output.
summary_output <- capture.output(summary(inla_model))

# Write the summary to a text file.
writeLines(summary_output, paste0(target_variable, "_inla_model_summary.txt"))

# Create plots for variables (fixed effects and spatial random effect)
if (length(dev.list()) > 0) {  # Close any open graphics devices
  dev.off()
}

# options(vsc.dev.args = list(width = 8500, height = 6500, pointsize = 12, res = 600)) # Optional

model_components <- c(selected_covariates, "site_spde")

effect_plots <- lapply(model_components, function(var) {
  plot(inla_model, var) +
    geom_vline(xintercept = 0, linetype = 2) +
    ggtitle(var) +
    theme(
      plot.title = element_text(size = 20),  # Aumenta o tamanho do título
      axis.title.x = element_text(size = 20),  # Aumenta o tamanho do rótulo do eixo x
      axis.title.y = element_text(size = 20),  # Aumenta o tamanho do rótulo do eixo y
      axis.text.x = element_text(size = 20),   # Aumenta o tamanho dos textos do eixo x
      axis.text.y = element_text(size = 20)    # Aumenta o tamanho dos textos do eixo y
    )
})

# Combine plots into a single panel
combined_plot <- wrap_plots(effect_plots, ncol = 3)
print(combined_plot)
ggsave(paste0(target_variable, "_effect_plot.tiff"), combined_plot, width = 15, height = 12, dpi = 600)

# --- 13. Prediction ---
# Prediction formula
prediction_formula <- as.formula(paste("~ Intercept +",
                             paste(selected_covariates, collapse = " + "),
                             "+ site_spde"))

predictions <- predict(inla_model, prediction_grid, prediction_formula, num.threads =-1)
predictions_SSP245_2021_2040 <- predict(inla_model, prediction_grid_SSP245_2021_2040, prediction_formula, num.threads =-1)
predictions_SSP245_2041_2060 <- predict(inla_model, prediction_grid_SSP245_2041_2060, prediction_formula, num.threads =-1)
predictions_SSP585_2021_2040 <- predict(inla_model, prediction_grid_SSP585_2021_2040, prediction_formula, num.threads =-1)
predictions_SSP585_2041_2060 <- predict(inla_model, prediction_grid_SSP585_2041_2060, prediction_formula, num.threads =-1)

# --- 14. Rasterization and Inverse Transformation ---

# Function to rasterize and mask (without inverse transformation)
create_masked_raster <- function(prediction_data, raster_template, field_name, mask_raster) {
  # Rasterize the prediction data to match the raster template.
  rasterized_data <- terra::rasterize(x = prediction_data[field_name], y = raster_template, field = field_name, fun = mean)

  # Mask the rasterized data using the specified mask.
  masked_data <- terra::mask(rasterized_data, mask_raster, maskvalues = NA)

  # Return the masked raster.
  return(masked_data)
}



# Rasterize mean, sd, and quantiles; then mask (without inverse transformation)
raster_mean <- create_masked_raster(predictions, covariate_raster[[1]], "mean", mask_raster)
plot(raster_mean)
raster_sd <- create_masked_raster(predictions, covariate_raster[[1]], "sd", mask_raster)
raster_q0.975 <- create_masked_raster(predictions, covariate_raster[[1]], "q0.975", mask_raster)
raster_q0.025 <- create_masked_raster(predictions, covariate_raster[[1]], "q0.025", mask_raster)

# ... and for the future scenarios:
raster_mean_SSP245_2021_2040  <- create_masked_raster(predictions_SSP245_2021_2040, covariate_raster[[1]], "mean", mask_raster)
raster_mean_SSP245_2041_2060  <- create_masked_raster(predictions_SSP245_2041_2060, covariate_raster[[1]], "mean", mask_raster)
raster_mean_SSP585_2021_2040  <- create_masked_raster(predictions_SSP585_2021_2040, covariate_raster[[1]], "mean", mask_raster)
raster_mean_SSP585_2041_2060  <- create_masked_raster(predictions_SSP585_2041_2060, covariate_raster[[1]], "mean", mask_raster)

# Calculate uncertainty metrics
raster_HPDCI <- raster_q0.975 - raster_q0.025
raster_RWPIR <- raster_HPDCI / raster_mean

# Rename the raster objects.
names(raster_mean) <- "mean"
names(raster_sd) <- "sd"
names(raster_q0.975) <- "q0.975"
names(raster_q0.025) <- "q0.025"

# Rename future scenario rasters
names(raster_mean_SSP245_2021_2040) <- "mean_SSP245_2021_2040"
names(raster_mean_SSP245_2041_2060) <- "mean_SSP245_2041_2060"
names(raster_mean_SSP585_2021_2040) <- "mean_SSP585_2021_2040"
names(raster_mean_SSP585_2041_2060) <- "mean_SSP585_2041_2060"

# Rename uncertainty metrics rasters
names(raster_HPDCI) <- "HPDCI"
names(raster_RWPIR) <- "RWPIR"

# Inverse transform the rasters before saving.
raster_mean_transformed <- predict(transformation_object, newdata = raster_mean, inverse = TRUE)
raster_sd_transformed <- predict(transformation_object, newdata = raster_sd, inverse = TRUE)
raster_q0.975_transformed <- predict(transformation_object, newdata = raster_q0.975, inverse = TRUE)
raster_q0.025_transformed <- predict(transformation_object, newdata = raster_q0.025, inverse = TRUE)
raster_HPDCI_transformed <- predict(transformation_object, newdata = raster_HPDCI, inverse = TRUE)
raster_RWPIR_transformed <- predict(transformation_object, newdata = raster_RWPIR, inverse = TRUE)

raster_mean_SSP245_2021_2040_transformed <- predict(transformation_object, newdata = raster_mean_SSP245_2021_2040, inverse = TRUE)
raster_mean_SSP245_2041_2060_transformed <- predict(transformation_object, newdata = raster_mean_SSP245_2041_2060, inverse = TRUE)
raster_mean_SSP585_2021_2040_transformed <- predict(transformation_object, newdata = raster_mean_SSP585_2021_2040, inverse = TRUE)
raster_mean_SSP585_2041_2060_transformed <- predict(transformation_object, newdata = raster_mean_SSP585_2041_2060, inverse = TRUE)

# Save transformed rasters (using descriptive names).

writeRaster(raster_mean_transformed, paste0("raster_mean_", target_variable, ".tif"), overwrite=TRUE)
writeRaster(raster_sd_transformed, paste0("raster_sd_", target_variable, ".tif"), overwrite=TRUE)
writeRaster(raster_q0.975_transformed, paste0("raster_q0.975_", target_variable, ".tif"), overwrite=TRUE)
writeRaster(raster_q0.025_transformed, paste0("raster_q0.025_", target_variable, ".tif"), overwrite=TRUE)
writeRaster(raster_HPDCI_transformed, paste0("raster_HPDCI_", target_variable, ".tif"), overwrite=TRUE)
writeRaster(raster_RWPIR_transformed, paste0("raster_RWPIR_", target_variable, ".tif"), overwrite=TRUE)

writeRaster(raster_mean_SSP245_2021_2040_transformed, paste0("raster_SSP245_2021_2040_mean_", target_variable, ".tif"), overwrite=TRUE)
writeRaster(raster_mean_SSP245_2041_2060_transformed, paste0("raster_SSP245_2041_2060_mean_", target_variable, ".tif"), overwrite=TRUE)
writeRaster(raster_mean_SSP585_2021_2040_transformed, paste0("raster_SSP585_2021_2040_mean_", target_variable, ".tif"), overwrite=TRUE)
writeRaster(raster_mean_SSP585_2041_2060_transformed, paste0("raster_SSP585_2041_2060_mean_", target_variable, ".tif"), overwrite=TRUE)

# --- 15. Model Validation ---

# Extract predicted values for the test set.
predicted_values <- terra::extract(raster_mean, test_data)[['mean']]
observed_values <- test_data[[target_variable]]

# Remove NA values (important for accurate metrics).
valid_indices <- !is.na(observed_values) & !is.na(predicted_values)
observed_values <- observed_values[valid_indices]
predicted_values <- predicted_values[valid_indices]

# Transform the predicted and observed values to the original scale (outside of create_masked_raster).
predicted_original <- predict(transformation_object, newdata = predicted_values, inverse = TRUE)
observed_original <- predict(transformation_object, newdata = observed_values, inverse = TRUE)

# Calculate validation metrics.
validation_metrics <- list(
  MAE = metrica::MAE(data = NULL, observed_original, predicted_original, na.rm = TRUE),
  MSE = metrica::MSE(data = NULL, observed_original, predicted_original, na.rm = TRUE),
  RMSE = metrica::RMSE(data = NULL, observed_original, predicted_original, na.rm = TRUE),
  RRMSE = metrica::RRMSE(data = NULL, observed_original, predicted_original, na.rm = TRUE),
  R2 = metrica::R2(data = NULL, observed_values, predicted_values, na.rm = TRUE),
  NSE = metrica::NSE(data = NULL, observed_values, predicted_values, na.rm = TRUE),
  CCC = metrica::CCC(data = NULL, observed_values, predicted_values, na.rm = TRUE)
)

print(validation_metrics)

# Create a Predicted vs. Observed plot (using original scale)
validation_df <- data.frame(Observed = observed_original, Predicted = predicted_original)

# Calculate a reasonable position for the text annotation
x_text <- min(validation_df$Predicted) + 0.1 * diff(range(validation_df$Predicted))
y_text <- max(validation_df$Observed) - 0.1 * diff(range(validation_df$Observed))


validation_plot <- ggplot(validation_df, aes(x = Predicted, y = Observed)) +
  geom_point(color = "blue", size = 2, alpha = 0.6) +
  geom_smooth(method = "lm", color = "red", se = FALSE) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "gray") +
  labs(title = "Predicted vs. Observed Values", x = "Predicted", y = "Observed") +
  theme_minimal(base_size = 14) +
  annotate("text", x = x_text, y = y_text,
           label = paste(sapply(names(validation_metrics), function(m) sprintf("%s: %.2f", m, validation_metrics[[m]])), collapse = "\n"),
           hjust = 0, vjust = 1, color = "black", size = 4)

print(validation_plot)
ggsave(paste0(target_variable, "_validation_plot.tiff"), validation_plot, width = 8, height = 6, dpi = 600)


# Optional: Histogram of Observed vs Predicted
histogram_comparison <- data.frame(Observed = observed_original, Predicted = predicted_original)

bar_validation_plot <- ggplot(histogram_comparison) +
  geom_histogram(aes(x = Observed, fill = "Observed"), bins = 30, alpha = 0.6, position = "identity") +
  geom_histogram(aes(x = Predicted, fill = "Predicted"), bins = 30, alpha = 0.6, position = "identity") +
  scale_fill_viridis_d(name = "Data", labels = c("Observed", "Predicted")) +
  labs(x = target_variable, y = "Frequency", title = "Distribution of Observed vs Predicted Values") +
  theme_minimal(base_size = 14)

print(bar_validation_plot)
ggsave(paste0(target_variable, "_bar_validation_plot.tiff"), bar_validation_plot, width = 8, height = 6, dpi = 600)

# --- END ---
