# Arabidopsis leaf area | Self-contained Shiny app
# Copyright (c) 2026 David Karpovsky. See CITATION.cff for citation information.
# Run in RStudio: install.packages(c("shiny", "ranger", "png", "jpeg"))
# Then open this file and click Source, or run: Rscript arabidopsis_area_app.R
# The Guide tab documents the workflow, model, area calculation and outputs.
# The app runs locally. Session edits are kept while its window is open.
# See README.md for installation, example data, and verification.

tray_colors <- c(border = "#3AA8FF", soil = "#A56B3F",
                 leaf = "#54D645", background = "#202020")
plant_classes <- c("soil", "leaf", "background")

read_tray_image <- function(path) {
  path <- normalizePath(path, winslash = "/", mustWork = TRUE)
  image <- switch(tolower(tools::file_ext(path)),
                  png = png::readPNG(path),
                  jpg = jpeg::readJPEG(path),
                  jpeg = jpeg::readJPEG(path),
                  stop("Use an RGB PNG or JPEG image."))
  if (length(dim(image)) != 3L || dim(image)[3] < 3L) {
    stop("Use a color (RGB) image.")
  }
  image[, , 1:3, drop = FALSE]
}

plot_tray <- function(image, zoom = 1, center_x = 50, center_y = 50) {
  window_pixels <- function(size, center) {
    count <- max(1L, ceiling(size / zoom))
    first <- min(size - count + 1L, max(1L, round(1 + (size - 1) * center / 100 - (count - 1) / 2)))
    c(first, first + count - 1L)
  }
  x <- window_pixels(dim(image)[2], center_x)
  y <- window_pixels(dim(image)[1], center_y)
  graphics::par(mar = rep(0, 4))
  graphics::plot(NA, xlim = x + c(-.5, .5), ylim = rev(y + c(-.5, .5)),
                 asp = 1, xaxs = "i", yaxs = "i", axes = FALSE, xlab = "", ylab = "")
  # Limit preview conversion to the display resolution. Measurement uses the original array.
  sample_axis <- function(bounds, limit) {
    count <- min(diff(bounds) + 1, ceiling(limit))
    round(seq(bounds[1], bounds[2], length.out = count))
  }
  device <- grDevices::dev.size("px")
  rows <- sample_axis(y, device[2])
  cols <- sample_axis(x, device[1])
  graphics::rasterImage(as.raster(image[rows, cols, , drop = FALSE]),
                        x[1] - .5, y[2] + .5, x[2] + .5, y[1] - .5,
                        interpolate = FALSE)
}

write_tray_overlay <- function(image, leaves, output) {
  if (!identical(dim(leaves), dim(image)[1:2])) {
    stop("The photo and leaf mask have different sizes. Choose the original photo used for measurement.")
  }
  index <- which(leaves)
  plane_size <- length(leaves)
  opacity <- 0.6
  image[index] <- (1 - opacity) * image[index] + opacity
  image[index + plane_size] <- (1 - opacity) * image[index + plane_size]
  image[index + 2 * plane_size] <- (1 - opacity) * image[index + 2 * plane_size]
  png::writePNG(image, output)
  invisible(output)
}

tray_features <- function(image, index) {
  h <- dim(image)[1]
  w <- dim(image)[2]
  n <- h * w
  r <- image[index]
  g <- image[index + n]
  b <- image[index + 2 * n]
  hsv <- grDevices::rgb2hsv(r, g, b)
  y <- (index - 1) %% h + 1
  x <- (index - 1) %/% h + 1
  step <- max(1, round(min(h, w) / 400))
  value_at <- function(x, y) {
    j <- y + (x - 1) * h
    pmax(image[j], image[j + n], image[j + 2 * n])
  }
  left <- value_at(pmax(1, x - step), y)
  right <- value_at(pmin(w, x + step), y)
  above <- value_at(x, pmax(1, y - step))
  below <- value_at(x, pmin(h, y + step))
  data.frame(red = r, green = g, blue = b,
             hue_cos = cos(2 * pi * hsv["h", ]), hue_sin = sin(2 * pi * hsv["h", ]),
             saturation = hsv["s", ], value = hsv["v", ],
             excess_green = 2 * g - r - b,
             neighbor_value = (left + right + above + below) / 4,
             local_contrast = pmax(left, right, above, below, hsv["v", ]) -
               pmin(left, right, above, below, hsv["v", ]))
}

train_tray <- function(labels_csv, model_file = "tray_model.rds",
                       pixels_per_class_per_image = 2500L, seed = 42L,
                       classes = names(tray_colors)) {
  labels <- utils::read.csv(labels_csv, stringsAsFactors = FALSE)
  fields <- c("image", "class", "x1", "y1", "x2", "y2")
  if (!all(fields %in% names(labels)) || nrow(labels) == 0L ||
      anyNA(labels[fields]) || any(!labels$class %in% classes)) {
    stop("Provide training boxes for ", paste(classes, collapse = ", "),
         " with image, class, x1, y1, x2 and y2.")
  }
  set.seed(seed)
  training <- lapply(split(labels, labels$image), function(boxes) {
    image <- read_tray_image(boxes$image[1])
    h <- dim(image)[1]
    w <- dim(image)[2]
    box_classes <- match(boxes$class, classes)
    tagged <- integer(h * w)
    for (i in seq_len(nrow(boxes))) {
      box <- unlist(boxes[i, c("x1", "y1", "x2", "y2")], use.names = FALSE)
      if (!is.numeric(box) || any(!is.finite(box)) || any(box != floor(box)) ||
          any(box < 1) || box[1] > box[3] || box[2] > box[4] ||
          box[3] > w || box[4] > h) {
        stop("A training box falls outside its image or has invalid coordinates.")
      }
      index <- as.vector(outer(box[2]:box[4], (box[1]:box[3] - 1) * h, "+"))
      previous <- tagged[index]
      tagged[index] <- ifelse(previous %in% c(0L, box_classes[i]), box_classes[i], -1L)
    }
    if (any(tagged == -1L)) {
      warning("Omitted pixels with conflicting labels in ", basename(boxes$image[1]))
    }
    picked <- unlist(lapply(seq_along(classes), function(class) {
      candidates <- which(tagged == class)
      count <- min(length(candidates), pixels_per_class_per_image)
      candidates[sample.int(length(candidates), count)]
    }))
    if (!length(picked)) return(NULL)
    features <- tray_features(image, picked)
    features$class <- classes[tagged[picked]]
    features
  })
  training <- do.call(rbind, training)
  if (is.null(training)) stop("No usable labeled pixels remain.")
  training$class <- factor(training$class, levels = classes)
  counts <- table(training$class)
  if (any(counts < 10L)) {
    stop("Label at least 10 usable pixels of every class. Missing or sparse: ",
         paste(names(counts)[counts < 10L], collapse = ", "))
  }
  print(counts)
  model <- ranger::ranger(class ~ ., data = training, num.trees = 250L,
                          probability = TRUE, seed = seed)
  model$tray_classes <- classes
  saveRDS(model, model_file)
  invisible(model)
}
measure_tray <- function(image, model, grid, output_dir = "tray_results",
                         image_id = tools::file_path_sans_ext(basename(image)),
                         pixels_per_mm = NULL, leaf_cutoff = NULL, pixels_per_cm = NULL,
                         fast = FALSE) {
  if (is.character(model)) model <- readRDS(model)
  if (!is.null(pixels_per_mm) && !is.null(pixels_per_cm)) {
    stop("Supply one scale, in pixels per centimeter or pixels per millimeter.")
  }
  area_unit <- "px2"
  scale <- pixels_per_cm
  if (!is.null(pixels_per_cm)) {
    area_unit <- "cm2"
  } else if (!is.null(pixels_per_mm)) {
    area_unit <- "mm2"
    scale <- pixels_per_mm
  }
  if (!is.null(scale) &&
      (length(scale) != 1L || !is.numeric(scale) || !is.finite(scale) || scale <= 0)) {
    stop("The image scale must be a positive number.")
  }
  if (!is.null(leaf_cutoff) && (length(leaf_cutoff) != 1L ||
      !is.finite(leaf_cutoff) || leaf_cutoff < 0 || leaf_cutoff > 1)) {
    stop("leaf_cutoff must be between 0 and 1.")
  }
  if (length(image_id) != 1L || is.na(image_id) || !nzchar(image_id) ||
      grepl("[/\\\\:]", image_id)) stop("Use a plain filename for image_id.")
  pixels <- if (is.character(image)) read_tray_image(image) else image
  h <- dim(pixels)[1]
  w <- dim(pixels)[2]
  selected <- "plant_id" %in% names(grid)
  id_column <- if (selected) "plant_id" else "pot_id"
  group_column <- if (selected) "group" else "treatment"
  coordinate_fields <- c("x1", "y1", "x2", "y2")
  identity_fields <- if (selected) id_column else c(id_column, "row", "column")
  fields <- c(identity_fields, coordinate_fields)
  if (!all(fields %in% names(grid)) || nrow(grid) == 0L || anyNA(grid[fields])) {
    stop("Use a valid pot layout in this image's pixel coordinates.")
  }
  coordinates <- unlist(grid[coordinate_fields], use.names = FALSE)
  if (!is.numeric(coordinates) || any(!is.finite(coordinates)) ||
      any(coordinates != floor(coordinates)) || anyDuplicated(grid[[id_column]]) ||
      any(grid$x1 < 1 | grid$y1 < 1 |
      grid$x2 > w | grid$y2 > h | grid$x1 > grid$x2 | grid$y1 > grid$y2)) {
    stop("Use a valid pot layout in this image's pixel coordinates.")
  }
  if (!group_column %in% names(grid)) grid[[group_column]] <- NA_character_
  classes <- model$tray_classes
  if (is.null(classes)) classes <- names(tray_colors)
  inside <- matrix(FALSE, h, w)
  for (i in seq_len(nrow(grid))) {
    rows <- grid$y1[i]:grid$y2[i]
    cols <- grid$x1[i]:grid$x2[i]
    if (any(inside[rows, cols])) stop("Plant selections must not overlap.")
    inside[rows, cols] <- TRUE
  }
  ids <- which(inside)
  predicted <- rep(match("background", classes), h * w)
  chunk_size <- 100000L
  for (start in seq.int(1L, length(ids), by = chunk_size)) {
    index <- ids[start:min(length(ids), start + chunk_size - 1L)]
    trees <- if (fast) min(64L, model$num.trees) else model$num.trees
    scores <- predict(model, data = tray_features(pixels, index), num.trees = trees)$predictions
    scores <- scores[, classes, drop = FALSE]
    best <- max.col(scores, ties.method = "first")
    if (!is.null(leaf_cutoff)) {
      weak_leaf <- best == match("leaf", classes) & scores[, "leaf"] < leaf_cutoff
      other <- setdiff(classes, "leaf")
      if (any(weak_leaf)) {
        next_best <- max.col(scores[weak_leaf, other, drop = FALSE], ties.method = "first")
        best[weak_leaf] <- match(other[next_best], classes)
      }
    }
    predicted[index] <- best
  }
  classified <- matrix(predicted, h, w)
  output_fields <- c(identity_fields, group_column)
  if (selected) output_fields <- c(output_fields, coordinate_fields)
  out <- data.frame(image_id = image_id, grid[output_fields], trees_used = trees)
  counts <- t(vapply(seq_len(nrow(grid)), function(i) {
    tabulate(classified[grid$y1[i]:grid$y2[i], grid$x1[i]:grid$x2[i]],
             nbins = length(classes))
  }, integer(length(classes))))
  for (i in seq_along(classes)) out[[paste0(classes[i], "_px")]] <- counts[, i]
  area_field <- "leaf_px"
  if (!is.null(scale)) {
    area_field <- paste0("leaf_", area_unit)
    out[[area_field]] <- out$leaf_px / scale^2
  }
  summary <- data.frame(image_id = character(), treatment = character(),
                        n_pots = integer(), total_leaf_area = numeric(),
                        mean_leaf_area = numeric(), sd_leaf_area = numeric(),
                        area_unit = character())
  if (selected) {
    names(summary)[2:3] <- c("group", "n_plants")
    summary$se_leaf_area <- numeric()
    summary$ci95_lower <- numeric()
    summary$ci95_upper <- numeric()
  }
  group_labels <- out[[group_column]]
  labeled <- which(!is.na(group_labels) & nzchar(group_labels))
  for (group in split(labeled, group_labels[labeled])) {
    area <- out[[area_field]][group]
    n <- length(area)
    average <- mean(area)
    sd <- stats::sd(area)
    row <- list(image_id, group_labels[group[1]], n, sum(area), average, sd, area_unit)
    if (selected) {
      se <- sd / sqrt(n)
      margin <- if (n > 1L) stats::qt(0.975, df = n - 1L) * se else NA_real_
      row <- c(row, list(se, average - margin, average + margin))
    }
    summary[nrow(summary) + 1L, ] <- row
  }
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  target <- function(suffix) file.path(output_dir, paste0(image_id, suffix))
  leaves <- classified == match("leaf", classes)
  overlay_file <- write_tray_overlay(pixels, leaves, target("_overlay.png"))
  utils::write.csv(out, target(if (selected) "_plants.csv" else "_pots.csv"), row.names = FALSE)
  utils::write.csv(summary, target(if (selected) "_groups.csv" else "_treatments.csv"),
                   row.names = FALSE)
  invisible(list(pots = out, treatments = summary, overlay_file = overlay_file))
}

# Interface and documentation ---------------------------------------------------

packages <- c("shiny", "ranger", "png", "jpeg")
missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) {
  stop("Install the required packages in R first: install.packages(c(",
       paste(shQuote(missing), collapse = ", "), "))", call. = FALSE)
}
library(shiny)
options(shiny.maxRequestSize = 100 * 1024^2)

class_names <- c(soil = "Soil", leaf = "Plant tissue", background = "Background")
class_choices <- setNames(plant_classes, unname(class_names[plant_classes]))

guide <- tags$article(class = "guide",
  h2("Arabidopsis leaf area guide"),
  h3("Run the app"),
  p("This single R file contains the interface and analysis. Install the packages once, then open the file in RStudio and click Source."),
  tags$pre('install.packages(c("shiny", "ranger", "png", "jpeg"))'),
  p("You can also run Rscript arabidopsis_area_app.R in a terminal. The app opens locally in your browser. Keep the session open while editing, and download your model and results before closing it."),
  h3("Photo and scale"),
  p("Upload the original overhead PNG or JPEG. Use a scale bar or ruler in the plane of the leaves. Click its endpoints, enter the actual length in centimeters, and apply the scale. Undo the last click or clear the line if needed. You can update the length and reapply the scale at any time."),
  p("Roll the mouse wheel over a detail to zoom, or use + and −. Click Move and drag to pan, then Resume selection to mark plants. Fit restores the whole photo. Finish drawing a rectangle before moving the view."),
  h3("Train the model"),
  p("Select soil, plant tissue, or background. Drag a small rectangle containing only that class, then click Add example. Use varied examples across several photos. Include shaded and pale leaves, wet and dry soil, and tray plastic or gaps. Use the photo selector to switch among uploaded training photos."),
  p("Choose a patch from the list to correct its label or position, or remove it. Undo restores the previous patch list. Train after you finish editing the examples. You can download the fitted model as an RDS file, or load one from the earlier three-class R workflow."),
  h3("How it learns"),
  p("Each labeled pixel is an example. The app omits pixels with conflicting labels and samples up to 2,500 pixels per class per photo. It uses red, green and blue values, hue, saturation, brightness, excess green, and the brightness and contrast of nearby pixels. The ranger package fits a random forest with 250 trees. Each tree uses these features to distinguish the labeled classes. The forest averages their class probabilities and assigns the class with the highest probability to each pixel."),
  h3("Plants and groups"),
  p("Enter or select a group name, drag a rectangle around the whole visible rosette, and add the plant. Repeat for each plant. Select a plant to change its group, replace its rectangle, or remove it. To fix a group name for several plants, select a member of the group, enter the corrected name, and choose Rename whole group. Undo reverses the latest plant edit for the active photo. You can revisit the earlier tabs without losing your selections."),
  p("Keep each rectangle around one rosette and avoid overlapping rectangles. The selection rectangle assigns leaf pixels to a plant, so keep neighboring leaves outside it."),
  h3("How it counts"),
  p("The model classifies pixels inside each selected rectangle. Only pixels assigned to plant tissue contribute to projected leaf area. The scale in pixels per centimeter is the pixel length of the reference line divided by its real length in centimeters."),
  tags$pre("Projected leaf area (cm²) = plant pixels / (pixels per cm)²"),
  p("For example, 1,511 pixels at 22.16 pixels per centimeter give about 3.08 cm². The red overlay shows the exact pixels counted. Leaves hidden by other leaves are outside the visible projected area."),
  h3("Read and validate the results"),
  p("Download the red overlay and the individual and group CSVs. The individual table includes the group, rectangle coordinates, counts by class, and leaf area in cm². The group table reports sample size, total and mean area, standard deviation, standard error, and a 95% t confidence interval. A group with one plant has blank uncertainty fields. These statistics describe variability among selected plants. Treatment inference needs independent experimental units."),
  p("The group mean is the sum of the individual areas divided by the number of plants. Standard error is the sample standard deviation divided by the square root of the group size. The confidence interval uses the Student t distribution with group size minus one degrees of freedom."),
  p("Review the overlay for red on soil, missed leaf tissue, or leaves cut off by selection edges. To estimate measurement error, compare against manually outlined rosettes on photos held out from training. Check calibration separately with a known reference length."),
  h3("If a step needs correction"),
  p("If the Train model button reports too few examples, add more small, unambiguous patches for the named class. After editing examples, train again to include those edits. After correcting the scale, groups, or rectangles, click Measure again. The results and download links return once the current inputs have been measured.")
)

photo_view <- function(id, ...) {
  button <- function(label, action) tags$button(type = "button", class = "btn btn-default",
                                                 `data-nav` = action, label)
  div(class = "panel-view photo-view", `data-plot` = id,
      button("−", "out"), button("+", "in"), button("Fit", "fit"), button("Move", "move"),
      div(class = "photo-frame", style = "position:relative",
          plotOutput(id, height = "70vh", ...),
          div(class = "pan-pad", style = "display:none;position:absolute;inset:0;cursor:grab;touch-action:none")))
}

ui <- fluidPage(
  tags$head(
    tags$script(HTML("
      document.addEventListener('DOMContentLoaded', function() {
        document.querySelectorAll('.photo-view').forEach(function(view) {
          const frame = view.querySelector('.photo-frame'), pad = view.querySelector('.pan-pad');
          function send(action, x=.5, y=.5, dx=0, dy=0) {
            Shiny.setInputValue(view.dataset.plot + '_nav', {action,x,y,dx,dy,
              aspect:frame.clientWidth/frame.clientHeight}, {priority:'event'});
          }
          view.querySelectorAll('[data-nav]').forEach(button => button.onclick = function() {
            if (button.dataset.nav === 'move') {
              const moving = pad.style.display === 'none';
              pad.style.display = moving ? 'block' : 'none';
              button.textContent = moving ? 'Resume selection' : 'Move';
            } else send(button.dataset.nav);
          });
          let timer, steps = 0;
          frame.addEventListener('wheel', function(e) {
            e.preventDefault();
            const rect = frame.getBoundingClientRect();
            steps += Math.sign(-e.deltaY);
            clearTimeout(timer);
            timer = setTimeout(function() {
              if (steps) send(steps > 0 ? 'in' : 'out', (e.clientX-rect.left)/rect.width,
                               (e.clientY-rect.top)/rect.height);
              steps = 0;
            }, 65);
          }, {passive:false});
          let start;
          pad.onpointerdown = e => {start=[e.clientX,e.clientY]; pad.setPointerCapture(e.pointerId);};
          pad.onpointercancel = () => {start=null;};
          pad.onpointerup = e => {
            if (start) send('pan', .5,.5,(start[0]-e.clientX)/frame.clientWidth,
                           (start[1]-e.clientY)/frame.clientHeight);
            start=null;
          };
        });
      });
    ")),
    tags$title("Arabidopsis leaf area"),
    tags$style(HTML("
      body { background:#f5f7f2; color:#19261f; font-family:Inter,'Segoe UI',sans-serif; }
      .container-fluid { max-width:1440px; padding:24px 32px; }
      .masthead { margin:0 0 20px; } h1 { font-size:32px; font-weight:700; margin:0 0 5px; }
      h2 { font-size:23px; margin-top:0; } h3 { font-size:17px; margin-top:22px; }
      .nav-tabs>li>a { color:#24563e; font-weight:600; } .tab-content { padding-top:20px; }
      .well,.panel-view,.guide { background:#fff; border:1px solid #dbe3d8; border-radius:12px; box-shadow:none; }
      .well { padding:18px; } .panel-view { padding:14px; overflow:auto; }
      .guide { padding:26px; max-width:920px; line-height:1.6; }
      .btn { margin:0 5px 6px 0; border-radius:7px; }
      .btn-primary { background:#235b42; border-color:#235b42; }
      .btn-primary:hover,.btn-primary:focus { background:#194731; border-color:#194731; }
      .step-actions { margin:14px 0 2px; }
      .status { color:#3d574a; margin:8px 0; min-height:20px; }
      .results-table { overflow:auto; }
      .shiny-output-error { color:#8a3429; }
      @media(max-width:700px) { .container-fluid { padding:15px; } h1 {font-size:25px;} }
    "))
  ),
  tags$header(class = "masthead", h1("Arabidopsis leaf area"),
              p("Calibrate a photo, train the model, and measure grouped rosettes.")),
  tabsetPanel(id = "step",
    tabPanel("Photo & scale", value = "scale",
      sidebarLayout(
        sidebarPanel(h2("Photo and scale"),
          fileInput("upload", "Add tray photos", multiple = TRUE, accept = c(".png", ".jpg", ".jpeg")),
          selectInput("photo", "Photo to measure", choices = NULL),
          p("Click both ends of the scale bar or a known distance in the photo."),
          numericInput("length_cm", "Reference length (cm)", value = NA, min = 0),
          actionButton("apply_scale", "Apply scale", class = "btn-primary"),
          actionButton("undo_point", "Undo last click"), actionButton("clear_line", "Clear line"),
          textOutput("scale_status", container = function(...) div(class = "status", ...)),
          div(class = "step-actions", actionButton("to_training", "Next: Training"))
        ),
        mainPanel(photo_view("scale_plot", click = "scale_click"))
      )
    ),
    tabPanel("Training", value = "training",
      sidebarLayout(
        sidebarPanel(h2("Training examples"),
          selectInput("training_photo", "Training photo", choices = NULL),
          selectInput("label_class", "Example class", choices = class_choices),
          p("Drag a small box containing only the selected class, then add it."),
          actionButton("add_patch", "Add example", class = "btn-primary"),
          selectInput("patch_id", "Example to edit", choices = NULL),
          actionButton("relabel_patch", "Change class"), actionButton("move_patch", "Replace box"),
          actionButton("remove_patch", "Remove"), actionButton("undo_patch", "Undo edit"),
          textOutput("training_counts", container = function(...) div(class = "status", ...)),
          actionButton("train", "Train model", class = "btn-primary"),
          fileInput("load_model", "Load your saved model (optional)", accept = ".rds"),
          uiOutput("model_download"), textOutput("model_status", container = function(...) div(class = "status", ...)),
          div(class = "step-actions", actionButton("back_scale", "Back"), actionButton("to_plants", "Next: Plants & groups"))
        ),
        mainPanel(photo_view("training_plot", brush = brushOpts("patch_brush", delay = 0, resetOnNew = TRUE)))
      )
    ),
    tabPanel("Plants & groups", value = "plants",
      sidebarLayout(
        sidebarPanel(h2("Plant selections"),
          selectizeInput("group", "Group name", choices = NULL, options = list(create = TRUE,
                         placeholder = "Type a name and press Enter")),
          p("Drag a box around one whole rosette and click Add plant."),
          actionButton("add_plant", "Add plant", class = "btn-primary"),
          selectInput("plant_id", "Plant to edit", choices = NULL),
          actionButton("change_group", "Change group"), actionButton("move_plant", "Replace box"),
          actionButton("remove_plant", "Remove"), actionButton("undo_plant", "Undo edit"),
          checkboxInput("fast", "Fast estimate (up to 64 trees)", FALSE),
          actionButton("rename_group", "Rename whole group"),
          textOutput("plant_status", container = function(...) div(class = "status", ...)),
          div(class = "step-actions", actionButton("back_training", "Back"), actionButton("measure", "Measure leaf area", class = "btn-primary"))
        ),
        mainPanel(photo_view("plant_plot", brush = brushOpts("plant_brush", delay = 0, resetOnNew = TRUE)))
      )
    ),
    tabPanel("Results", value = "results",
      div(class = "step-actions", actionButton("back_plants", "Back to plants"),
          actionButton("remeasure", "Measure again")),
      textOutput("result_status", container = function(...) div(class = "status", ...)),
      uiOutput("result_downloads"),
      photo_view("overlay_plot"),
      h3("Leaf area by group"), plotOutput("area_plot", height = "360px"),
      h3("Group comparisons"),
      p("Two-sided Welch tests with Holm adjustment. Interpret only if plants are independent experimental units."),
      tableOutput("comparisons"),
      h3("Group statistics"), div(class = "results-table", tableOutput("groups")),
      h3("Individual plants"), div(class = "results-table", tableOutput("individuals"))
    ),
    tabPanel("Guide", value = "guide", guide)
  )
)

# Session state and editing -----------------------------------------------------

server <- function(input, output, session) {
  working <- tempfile("arabidopsis-")
  dir.create(working)
  session$onSessionEnded(function() unlink(working, recursive = TRUE))
  empty_patches <- data.frame(id = character(), photo = character(), class = character(),
                              x1 = integer(), y1 = integer(), x2 = integer(), y2 = integer())
  empty_plants <- data.frame(plant_id = character(), group = character(),
                             x1 = integer(), y1 = integer(), x2 = integer(), y2 = integer())
  state <- reactiveValues(photos = list(), drafts = list(), patches = empty_patches,
                          patch_history = list(), model = NULL, model_labels = NULL,
                          model_version = 0L, result = NULL)
  notify <- function(message) showNotification(message, type = "error")
  guarded <- function(expr) tryCatch(expr, error = function(error) notify(conditionMessage(error)))
  photo <- reactive(state$photos[[req(input$photo)]])
  training_photo <- reactive(state$photos[[req(input$training_photo)]])
  photo_pixels <- reactive(read_tray_image(photo()$path))
  training_pixels <- reactive(read_tray_image(training_photo()$path))
  draft <- reactive(state$drafts[[req(input$photo)]])
  set_draft <- function(value) state$drafts[[input$photo]] <- value
  current_patches <- reactive(state$patches[state$patches$photo == req(input$training_photo), ])
  model_needs_training <- reactive(!is.null(state$model_labels) &&
                                    !identical(state$model_labels, state$patches))

  observeEvent(input$upload, {
    previous <- input$photo
    uploaded <- input$upload
    photos <- state$photos
    drafts <- state$drafts
    for (i in seq_len(nrow(uploaded))) guarded({
      id <- paste0("photo", length(photos) + 1L)
      name <- uploaded$name[i]
      path <- file.path(working, paste0(id, ".", tools::file_ext(name)))
      if (!file.copy(uploaded$datapath[i], path)) stop("Could not read the uploaded photo.")
      read_tray_image(path)
      photos[[id]] <- list(path = path, name = name)
      drafts[[id]] <- list(points = matrix(numeric(), 0, 2), length = NULL, scale = NULL,
                           plants = empty_plants, history = list())
    })
    state$photos <- photos
    state$drafts <- drafts
    if (length(photos)) {
      choices <- setNames(names(photos), vapply(photos, function(p) p$name, character(1)))
      updateSelectInput(session, "photo", choices = choices,
                        selected = if (isTruthy(previous)) previous else names(photos)[1])
      updateSelectInput(session, "training_photo", choices = choices,
                        selected = if (isTruthy(input$training_photo)) input$training_photo else names(photos)[1])
    }
  })

  navigate <- function(step) updateTabsetPanel(session, "step", selected = step)
  observeEvent(input$to_training, navigate("training"))
  observeEvent(input$back_scale, navigate("scale"))
  observeEvent(input$to_plants, navigate("plants"))
  observeEvent(input$back_training, navigate("training"))
  observeEvent(input$back_plants, navigate("plants"))

  observeEvent(input$photo, {
    current <- draft()
    updateNumericInput(session, "length_cm", value = if (is.null(current$length)) NA else current$length)
    session$resetBrush("plant_brush")
  })
  observeEvent(input$training_photo, session$resetBrush("patch_brush"))
  observeEvent(input$scale_click, {
    current <- draft()
    x <- input$scale_click$x
    y <- input$scale_click$y
    size <- dim(photo_pixels())
    if (x < .5 || x > size[2] + .5 || y < .5 || y > size[1] + .5) {
      return(notify("Click an endpoint inside the photo."))
    }
    if (nrow(current$points) == 2L) {
      showNotification("Undo a click or clear the line to draw another reference.", type = "message")
    } else {
      current$points <- rbind(current$points, c(x, y))
      current$scale <- NULL
      set_draft(current)
    }
  })
  observeEvent(input$undo_point, {
    current <- draft()
    if (nrow(current$points)) {
      current$points <- head(current$points, -1L)
      current$scale <- NULL
      set_draft(current)
    }
  })
  observeEvent(input$clear_line, {
    current <- draft()
    current$points <- matrix(numeric(), 0, 2)
    current$scale <- NULL
    set_draft(current)
  })
  observeEvent(input$apply_scale, {
    current <- draft()
    length_cm <- input$length_cm
    if (nrow(current$points) != 2L || length(length_cm) != 1L ||
        !is.finite(length_cm) || length_cm <= 0) {
      return(notify("Click two endpoints and enter a positive length in centimeters."))
    }
    distance <- sqrt(sum((current$points[2, ] - current$points[1, ])^2))
    if (distance <= 0) return(notify("Choose two distinct endpoints."))
    current$length <- length_cm
    current$scale <- distance / length_cm
    set_draft(current)
  })
  scale_ready <- reactive(!is.null(draft()$scale) && isTRUE(input$length_cm == draft()$length))
  output$scale_status <- renderText({
    if (!isTruthy(input$photo)) return("Upload a photo to begin.")
    if (scale_ready()) sprintf("Scale applied: %.2f pixels per cm", draft()$scale)
    else if (nrow(draft()$points) == 2L) "Enter the known length and click Apply scale."
    else paste(nrow(draft()$points), "of 2 endpoints selected")
  })
  views <- reactiveValues()
  for (plot_id in c("scale_plot", "training_plot", "plant_plot", "overlay_plot")) local({
    id <- plot_id
    observeEvent(input[[paste0(id, "_nav")]], {
      nav <- input[[paste0(id, "_nav")]]
      pixels <- if (id == "training_plot") training_pixels() else photo_pixels()
      size <- rev(dim(pixels)[1:2])
      old <- views[[id]] %||% c(1, 50, 50)
      zoom <- switch(nav$action, fit = 1, `in` = min(16, old[1]*1.6),
                     out = max(1, old[1]/1.6), pan = old[1])
      extent <- function(z) {
        span <- ceiling(size / z)
        c(max(span[1], span[2]*nav$aspect), max(span[2], span[1]/nav$aspect))
      }
      span <- ceiling(size / old[1])
      center <- pmax(span/2, pmin(size-span/2, (old[2:3]/100)*(size-1)+.5))
      center <- center + (c(nav$x,nav$y)-.5)*(extent(old[1])-extent(zoom)) +
                c(nav$dx,nav$dy)*extent(old[1])
      span <- ceiling(size / zoom)
      center <- pmax(span/2, pmin(size-span/2, center))
      views[[id]] <- c(zoom, 100*(center-.5)/pmax(1,size-1))
    })
  })
  draw_photo <- function(image, id) {
    view <- views[[id]] %||% c(1, 50, 50)
    plot_tray(image, view[1], view[2], view[3])
  }

  output$scale_plot <- renderPlot({
    validate(need(isTruthy(input$photo), "Upload a tray photo to set the scale."))
    draw_photo(photo_pixels(), "scale_plot")
    points <- draft()$points
    if (nrow(points)) graphics::points(points, pch = 21, bg = "#ffce48", cex = 1.3)
    if (nrow(points) == 2L) graphics::segments(points[1,1], points[1,2], points[2,1], points[2,2],
                                               col = "#ffce48", lwd = 2)
  }, res = 120)

  brush_box <- function(brush, size) {
    if (is.null(brush)) stop("Drag a rectangle on the photo first.")
    x <- sort(pmax(1L, pmin(size[2], round(c(brush$xmin, brush$xmax)))))
    y <- sort(pmax(1L, pmin(size[1], round(c(brush$ymin, brush$ymax)))))
    data.frame(x1 = x[1], y1 = y[1], x2 = x[2], y2 = y[2])
  }
  draw_boxes <- function(boxes, colors, labels, active) {
    if (!nrow(boxes)) return(invisible(NULL))
    graphics::rect(boxes$x1 - .5, boxes$y1 - .5, boxes$x2 + .5, boxes$y2 + .5,
                   border = colors, lwd = ifelse(labels %in% active, 3, 1.5))
    graphics::text((boxes$x1 + boxes$x2) / 2, boxes$y1, labels, pos = 1,
                   col = colors, font = 2, cex = .85)
  }
  next_id <- function(ids, prefix) {
    number <- if (length(ids)) max(as.integer(substring(ids, 2))) + 1L else 1L
    paste0(prefix, number)
  }
  observe({
    rows <- current_patches()
    choices <- setNames(rows$id, paste(rows$id, class_names[rows$class]))
    selected <- isolate(input$patch_id)
    updateSelectInput(session, "patch_id", choices = choices,
                      selected = if (isTRUE(selected %in% rows$id)) selected else tail(rows$id, 1))
  })
  save_patches <- function(rows) {
    state$patch_history <- c(state$patch_history, list(state$patches))
    state$patches <- rows
    session$resetBrush("patch_brush")
  }
  observeEvent(input$add_patch, guarded({
    box <- brush_box(input$patch_brush, dim(training_pixels()))
    rows <- state$patches
    save_patches(rbind(rows, data.frame(id = next_id(rows$id, "E"),
                        photo = input$training_photo, class = input$label_class, box)))
  }))
  edit_patch <- function(action) {
    rows <- state$patches
    index <- match(req(input$patch_id), rows$id)
    req(!is.na(index), rows$photo[index] == input$training_photo)
    if (action == "remove") rows <- rows[-index, ]
    if (action == "class") rows$class[index] <- input$label_class
    if (action == "box") rows[index, c("x1", "y1", "x2", "y2")] <-
      brush_box(input$patch_brush, dim(training_pixels()))
    save_patches(rows)
  }
  observeEvent(input$relabel_patch, guarded(edit_patch("class")))
  observeEvent(input$move_patch, guarded(edit_patch("box")))
  observeEvent(input$remove_patch, guarded(edit_patch("remove")))
  observeEvent(input$undo_patch, {
    history <- state$patch_history
    if (length(history)) {
      state$patches <- history[[length(history)]]
      state$patch_history <- head(history, -1L)
      session$resetBrush("patch_brush")
    }
  })
  output$training_plot <- renderPlot({
    validate(need(isTruthy(input$training_photo), "Upload a photo on the Photo & scale tab."))
    draw_photo(training_pixels(), "training_plot")
    rows <- current_patches()
    draw_boxes(rows, tray_colors[rows$class], rows$id, isolate(input$patch_id))
  }, res = 120)
  output$training_counts <- renderText({
    counts <- table(factor(state$patches$class, levels = plant_classes))
    paste(paste(class_names[names(counts)], as.integer(counts)), collapse = " · ")
  })
  observeEvent(input$train, guarded({
    rows <- state$patches
    if (!all(plant_classes %in% rows$class)) stop("Add examples of soil, plant tissue, and background first.")
    rows$image <- vapply(rows$photo, function(id) state$photos[[id]]$path, character(1))
    labels <- file.path(working, "labels.csv")
    utils::write.csv(rows, labels, row.names = FALSE)
    state$model <- withProgress(message = "Training the random forest", value = .5,
                                train_tray(labels, file.path(working, "model.rds"), classes = plant_classes))
    state$model_labels <- state$patches
    state$model_version <- state$model_version + 1L
  }))
  observeEvent(input$load_model, guarded({
    model <- readRDS(input$load_model$datapath)
    if (!inherits(model, "ranger") || !setequal(model$tray_classes, plant_classes) ||
        !identical(model$treetype, "Probability estimation") ||
        !identical(model$forest$independent.variable.names,
                   c("red", "green", "blue", "hue_cos", "hue_sin", "saturation", "value",
                     "excess_green", "neighbor_value", "local_contrast"))) {
      stop("Choose a three-class model saved by this app or the earlier tray script.")
    }
    state$model <- model
    state$model_labels <- NULL
    state$model_version <- state$model_version + 1L
  }))
  output$model_status <- renderText({
    if (is.null(state$model)) "Train a model or load a saved one."
    else if (model_needs_training()) "Examples changed. Train again to include your edits."
    else "Model ready for measurement."
  })
  output$model_download <- renderUI({
    if (!is.null(state$model)) downloadButton("save_model", "Download model")
  })
  output$save_model <- downloadHandler("arabidopsis_model.rds", function(file) saveRDS(state$model, file))

  observe({
    rows <- draft()$plants
    choices <- setNames(rows$plant_id, paste(rows$plant_id, rows$group))
    selected <- isolate(input$plant_id)
    updateSelectInput(session, "plant_id", choices = choices,
                      selected = if (isTRUE(selected %in% rows$plant_id)) selected else tail(rows$plant_id, 1))
    group <- isolate(input$group)
    updateSelectizeInput(session, "group", choices = unique(c(rows$group, group)), selected = group)
  })
  group_name <- function() {
    group <- trimws(if (is.null(input$group)) "" else input$group)
    if (!nzchar(group)) stop("Enter a group name and press Enter.")
    group
  }
  save_plants <- function(current, rows) {
    current$history <- c(current$history, list(current$plants))
    current$plants <- rows
    set_draft(current)
    session$resetBrush("plant_brush")
  }
  check_overlap <- function(rows, box) {
    if (any(rows$x1 <= box$x2 & rows$x2 >= box$x1 & rows$y1 <= box$y2 & rows$y2 >= box$y1)) {
      stop("This rectangle overlaps another plant. Adjust the box and try again.")
    }
  }
  observeEvent(input$add_plant, guarded({
    current <- draft()
    box <- brush_box(input$plant_brush, dim(photo_pixels()))
    rows <- current$plants
    check_overlap(rows, box)
    save_plants(current, rbind(rows, data.frame(plant_id = next_id(rows$plant_id, "P"),
                                               group = group_name(), box)))
  }))
  edit_plant <- function(action) {
    current <- draft()
    rows <- current$plants
    index <- match(req(input$plant_id), rows$plant_id)
    req(!is.na(index))
    if (action == "remove") rows <- rows[-index, ]
    if (action == "group") rows$group[index] <- group_name()
    if (action == "rename") rows$group[rows$group == rows$group[index]] <- group_name()
    if (action == "box") {
      box <- brush_box(input$plant_brush, dim(photo_pixels()))
      check_overlap(rows[-index, ], box)
      rows[index, names(box)] <- box
    }
    save_plants(current, rows)
  }
  observeEvent(input$change_group, guarded(edit_plant("group")))
  observeEvent(input$rename_group, guarded(edit_plant("rename")))
  observeEvent(input$move_plant, guarded(edit_plant("box")))
  observeEvent(input$remove_plant, guarded(edit_plant("remove")))
  observeEvent(input$undo_plant, {
    current <- draft()
    if (length(current$history)) {
      current$plants <- current$history[[length(current$history)]]
      current$history <- head(current$history, -1L)
      set_draft(current)
      session$resetBrush("plant_brush")
    }
  })
  output$plant_status <- renderText({
    if (!isTruthy(input$photo)) return("Choose the measurement photo on the Photo & scale tab.")
    rows <- draft()$plants
    if (!nrow(rows)) return("No plants selected yet.")
    counts <- table(rows$group)
    paste(paste0(names(counts), " (", as.integer(counts), ")"), collapse = " · ")
  })
  output$plant_plot <- renderPlot({
    validate(need(isTruthy(input$photo), "Choose the measurement photo on the Photo & scale tab."))
    draw_photo(photo_pixels(), "plant_plot")
    rows <- draft()$plants
    groups <- match(rows$group, unique(rows$group))
    draw_boxes(rows, grDevices::hsv((groups * .618) %% 1, .75, 1),
               rows$plant_id, isolate(input$plant_id))
  }, res = 120)

  signature <- reactive(list(photo = input$photo, scale = draft()$scale, plants = draft()$plants,
                             version = state$model_version, fast = isTRUE(input$fast)))
  measure <- function() {
    if (!isTruthy(input$photo)) stop("Choose the measurement photo first.")
    if (!scale_ready()) stop("Apply the scale on the Photo & scale tab.")
    if (is.null(state$model) || model_needs_training()) stop("Train or load a model on the Training tab.")
    if (!nrow(draft()$plants)) stop("Add at least one plant on the Plants & groups tab.")
    name <- tools::file_path_sans_ext(basename(photo()$name))
    folder <- tempfile("results-", tmpdir = working)
    result <- withProgress(message = "Measuring projected leaf area", value = .5,
      measure_tray(photo_pixels(), state$model, draft()$plants, folder, image_id = name,
                   pixels_per_cm = draft()$scale, fast = isTRUE(input$fast)))
    state$result <- list(data = result, folder = folder, name = name, signature = signature())
    navigate("results")
  }
  observeEvent(input$measure, guarded(measure()))
  observeEvent(input$remeasure, guarded(measure()))
  results_ready <- reactive(!is.null(state$result) && isTruthy(input$photo) && scale_ready() &&
                             !model_needs_training() && identical(state$result$signature, signature()))
  output$result_status <- renderText({
    if (is.null(state$result)) "Measure your selected plants to see results."
    else if (!results_ready()) "Inputs changed. Measure again to update the results."
    else if (isTRUE(input$fast)) "Fast estimate. Red marks the counted pixels." else "Red marks the pixels counted as plant area."
  })
  overlay_pixels <- reactive({
    req(results_ready())
    read_tray_image(state$result$data$overlay_file)
  })
  output$overlay_plot <- renderPlot({
    req(results_ready())
    draw_photo(overlay_pixels(), "overlay_plot")
  }, res = 120)
  output$area_plot <- renderPlot({
    req(results_ready())
    groups <- split(state$result$data$pots$leaf_cm2, state$result$data$pots$group)
    graphics::par(mar = c(7, 4.5, 1, 1))
    graphics::boxplot(groups, outline = FALSE, col = "#e0eee7", border = "#36594b",
                      ylim = range(unlist(groups)), ylab = "Projected leaf area (cm²)", las = 2)
    graphics::stripchart(groups, vertical = TRUE, method = "jitter", add = TRUE,
                         pch = 19, col = "#235b42")
  })
  output$comparisons <- renderTable({
    req(results_ready())
    groups <- split(state$result$data$pots$leaf_cm2, state$result$data$pots$group)
    validate(need(length(groups) >= 2L, "Add at least two groups for comparisons."))
    pairs <- combn(names(groups), 2L, simplify = FALSE)
    results <- do.call(rbind, lapply(pairs, function(pair) {
      a <- groups[[pair[1L]]]
      b <- groups[[pair[2L]]]
      test <- if (min(length(a), length(b)) >= 2L) {
        tryCatch(stats::t.test(a, b), error = function(error) NULL)
      }
      data.frame(Group = pair[1L], Compared_with = pair[2L],
                 Difference_cm2 = mean(a) - mean(b),
                 p = if (is.null(test)) NA_real_ else test$p.value)
    }))
    results$Holm_p <- format.pval(stats::p.adjust(results$p, method = "holm"), digits = 3,
                                     eps = 0.001, na.form = "Unavailable")
    results$p <- NULL
    results
  }, digits = 3)
  output$groups <- renderTable({ req(results_ready()); state$result$data$treatments }, digits = 3)
  output$individuals <- renderTable({
    req(results_ready())
    state$result$data$pots[c("plant_id", "group", "leaf_px", "leaf_cm2")]
  }, digits = 3)
  output$result_downloads <- renderUI({
    if (results_ready()) tagList(downloadButton("download_overlay", "Red overlay"),
                                 downloadButton("download_plants", "Individual CSV"),
                                 downloadButton("download_groups", "Group CSV"))
  })
  result_file <- function(suffix) {
    downloadHandler(
      filename = function() paste0(state$result$name, suffix),
      content = function(file) {
        req(results_ready())
        from <- file.path(state$result$folder, paste0(state$result$name, suffix))
        if (!file.copy(from, file, overwrite = TRUE)) stop("Could not download the result.")
      }
    )
  }
  output$download_overlay <- result_file("_overlay.png")
  output$download_plants <- result_file("_plants.csv")
  output$download_groups <- result_file("_groups.csv")


}

app <- shinyApp(ui, server)
if (sys.nframe() == 0L || interactive()) {
  runApp(app, host = "127.0.0.1", launch.browser = TRUE)
}
