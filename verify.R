# Run from this folder with: Rscript --vanilla verify.R
# This test uses the bundled synthetic image and checks the Shiny server workflow.
app_env <- new.env()
sys.source("arabidopsis_area_app.R", envir = app_env)
example_file <- "example_tray.png"

check <- function(condition, description) {
  if (!isTRUE(condition)) stop("Check failed: ", description, call. = FALSE)
}

upload <- function(path, type) {
  data.frame(name = basename(path), size = file.size(path),
             type = type, datapath = path)
}

brush <- function(xmin, ymin, xmax, ymax) {
  list(xmin = xmin, ymin = ymin, xmax = xmax, ymax = ymax)
}

# The ellipses in the example have known dimensions in the original image.
ellipse_pixels <- function(radius_x, radius_y) {
  sum(outer(-radius_y:radius_y, -radius_x:radius_x,
            function(y, x) (x / radius_x)^2 + (y / radius_y)^2 <= 1))
}
expected <- mapply(ellipse_pixels, c(53, 61, 70, 78), c(40, 44, 50, 59))

shiny::testServer(app_env$server, {
  session$setInputs(upload = upload(example_file, "image/png"))
  check("photo1" %in% names(state$photos), "example photo was accepted")
  session$setInputs(photo = "photo1", training_photo = "photo1")
  check(identical(dim(photo_pixels()), c(480L, 720L, 3L)), "RGB image upload")
  jpeg_file <- file.path(working, "example_tray.jpg")
  jpeg::writeJPEG(photo_pixels(), jpeg_file)
  check(identical(dim(app_env$read_tray_image(jpeg_file)), dim(photo_pixels())),
        "RGB JPEG decoding")

  session$setInputs(scale_click = list(x = 55, y = 450))
  session$setInputs(scale_click = list(x = 155, y = 450))
  session$setInputs(length_cm = 1, apply_scale = 1)
  check(scale_ready() && draft()$scale == 100, "100 pixels per cm")

  training_boxes <- list(soil = brush(88, 80, 104, 96),
                         leaf = brush(165, 115, 185, 135),
                         background = brush(10, 235, 30, 255))
  for (i in seq_along(training_boxes)) {
    session$setInputs(label_class = names(training_boxes)[i],
                      patch_brush = training_boxes[[i]], add_patch = i)
  }
  session$setInputs(train = 1)
  check(inherits(state$model, "ranger") && state$model$num.trees == 250,
        "three-class random forest training")

  boxes <- list(brush(82, 68, 277, 190), brush(426, 68, 641, 190),
                brush(82, 260, 277, 398), brush(426, 260, 641, 398))
  groups <- c("A", "B", "A", "B")
  for (i in seq_along(boxes)) {
    session$setInputs(group = groups[i], plant_brush = boxes[[i]], add_plant = i)
  }
  session$setInputs(fast = FALSE, measure = 1)
  check(results_ready(), "measurement results are available")
  result <- state$result
  plants <- utils::read.csv(file.path(result$folder, "example_tray_plants.csv"))
  check(identical(plants$group, groups), "plant identities and group assignments")
  check(all(plants$trees_used == 250) && all(plants$leaf_px == expected),
        "known leaf pixel counts with the full forest")
  check(isTRUE(all.equal(plants$leaf_cm2, expected / 10000)), "areas in cm2")

  stats <- utils::read.csv(file.path(result$folder, "example_tray_groups.csv"))
  check(all(stats$n_plants == 2) &&
          all(abs(stats$mean_leaf_area - as.numeric(tapply(expected / 10000, groups, mean))) < 1e-12),
        "group counts and means")
  check(grepl("Holm_p", output$comparisons, fixed = TRUE), "pairwise Welch test table")
  overlay <- png::readPNG(result$data$overlay_file)
  check(identical(dim(overlay), c(480L, 720L, 3L)) &&
          overlay[131, 180, 1] > photo_pixels()[131, 180, 1] &&
          identical(overlay[20, 20, ], photo_pixels()[20, 20, ]),
        "red overlay output")

  session$setInputs(load_model = upload(file.path(working, "model.rds"),
                                        "application/octet-stream"))
  check(state$model_version == 2 && !model_needs_training(), "saved model reload")
  session$setInputs(fast = TRUE, remeasure = 1)
  check(results_ready() && all(state$result$data$pots$trees_used == 64),
        "fast mode uses 64 trees")
})

cat("PASS: upload, calibration, training, measurement, CSVs, statistics, overlay and model reload.\n")
cat(R.version.string, "\n")
versions <- vapply(c("shiny", "ranger", "png", "jpeg"),
                   function(package) as.character(utils::packageVersion(package)), character(1))
print(versions)
