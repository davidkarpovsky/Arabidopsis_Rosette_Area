# Arabidopsis rosette area

A local Shiny app for measuring the visible, projected area of Arabidopsis rosettes from overhead RGB photos. Select a scale, train a pixel classifier, outline individual rosettes, and export areas in cm² with a visual check of the counted pixels.

## Requirements

| Requirement | What you need |
|---|---|
| R | Install [R from CRAN](https://cran.r-project.org/). This release was verified with R 4.6.1 on Windows. |
| Editor and browser | [RStudio Desktop](https://docs.posit.co/ide/user/download.html) is convenient for running the script. You can also run R from a terminal. The interface opens in your default web browser and runs locally. |
| R packages | `shiny` for the interface, `ranger` for the classifier, and `png` and `jpeg` for image files. R installs their dependencies with them. |
| Images | Overhead RGB PNG or JPEG files. Include a ruler or another reference of known length in the plane of the rosettes. Keep the original full-resolution files. The upload limit is 100 MiB per request. |
| Local storage | A writable R temporary directory for uploaded photos and intermediate results, plus a download folder for the files you want to keep. |

Run this once in the RStudio **Console** to install the packages. A network connection is needed for the installation.

```r
install.packages(c("shiny", "ranger", "png", "jpeg"), repos = "https://cloud.r-project.org")
```

The verification run used `shiny` 1.15.0, `ranger` 0.18.0, `png` 0.1-9, and `jpeg` 0.1-11. These are tested versions.

## Start the app

Download and extract the repository or release ZIP. In RStudio, open [arabidopsis_area_app.R](arabidopsis_area_app.R) and click **Source**. The browser opens the local app. To start it from a terminal, run this from the extracted folder.

```sh
Rscript arabidopsis_area_app.R
```

## Measure rosette area

1. **Photo & scale.** Click **Add tray photos** and choose one or more images. Under **Photo to measure**, select the tray to analyze. Click the two ends of a known length, enter that length in **Reference length (cm)**, and click **Apply scale**. Use **Undo last click** or **Clear line** to repeat the calibration. Calibrate each photo you analyze.
2. **Training.** Select a **Training photo** and an **Example class**. Drag a small rectangle containing **Soil**, **Plant tissue**, or **Background**, then click **Add example**. Repeat for all three classes. Include examples from shaded and bright areas and from any photos with different lighting or backgrounds. Keep each example within one class. Select a saved example to change its class, replace its box, or remove it. Click **Train model** once you have labeled all three classes.
3. **Save or reuse the model.** Click **Download model** to keep the trained model. In a later session use **Load your saved model (optional)** to restore it. After changing training examples, train again to include the edits.
4. **Plants & groups.** Enter a genotype or treatment in **Group name**, then press Enter. Drag a rectangle around the whole visible rosette and click **Add plant**. Repeat for every plant. Keep boxes separate and clear of neighboring plants. Use **Plant to edit** and **Change group**, **Replace box**, or **Remove** to correct a selection. **Undo edit** reverses the last plant edit. Clear **Fast estimate** for the full forest, or enable it for an estimate using up to 64 trees. Click **Measure leaf area**.
5. **Results.** Check the red overlay for missed leaves, wrongly included pixels, and clipped rosettes. If a box needs correction, use **Back to plants**, edit it, and click **Measure again**. Review the plant table and group plot. Download **Red overlay**, **Individual CSV**, and **Group CSV**. Give each tray photo a distinct filename so its exports remain easy to identify.
6. **Next tray.** Return to **Photo & scale**, select the next image, apply its scale, and select its plants and groups. Measure and download each tray's results before starting another measurement. The browser session keeps the photo selections and calibration while the app is running. Download the outputs and any fitted model before stopping R.

Use the mouse wheel or **+** and **−** to zoom. Click **Move** and drag to pan, then click **Resume selection** to mark a point or box. **Fit** returns to the full image.

### Output files

| Download | Contents |
|---|---|
| `*_plants.csv` | One row per selected plant with image ID, plant ID, group, box coordinates, tree count, class pixel counts, and projected area in `leaf_cm2`. |
| `*_groups.csv` | Sample size, total, mean, standard deviation, standard error, and 95% confidence interval per group in the selected photo. |
| `*_overlay.png` | The original photo with the pixels counted as leaf area shown in red. |
| `arabidopsis_model.rds` | The fitted classifier for reuse on photos with similar conditions. |

## Verify the installation

The reported package-installation prompt is expected on a fresh R installation. Installing the packages and opening the app checks startup. The following checks exercise the measurement workflow.

### Automated check

Run this command from the extracted repository folder.

```sh
Rscript --vanilla verify.R
```

If your terminal does not recognize `Rscript`, set the RStudio working directory to the extracted folder and run this command in the **Console**.

```r
system2(file.path(R.home("bin"), "Rscript"), c("--vanilla", "verify.R"))
```

The test uses a synthetic image with known leaf areas. It checks image upload, calibration, classifier training, exact pixel counts and areas, group assignments and summaries, CSV outputs, the red overlay, the comparison table, and reloading the classifier. A successful run prints `PASS` and the R and package versions. The synthetic image contains no research data.

### Browser check

1. Open the app and upload [example_tray.png](example_tray.png).
2. Set the length between the centers of the two black ticks on the bottom reference mark to **1 cm**. The expected scale is approximately **100 pixels/cm**.
3. Label a small patch inside a green ellipse as **Plant tissue**, a brown patch as **Soil**, and a light patch outside the four brown rectangles as **Background**. Train the model.
4. Add the two left ellipses to group **A** and the two right ellipses to group **B**. Draw each box around an entire ellipse. With the full forest the approximate areas are **0.66** (top left), **0.84** (top right), **1.10** (bottom left), and **1.44 cm²** (bottom right). Small differences are expected if you place the scale endpoints by eye.
5. Confirm that the overlay highlights the green ellipses, the individual CSV has four plants, and the group CSV has two plants per group. Open all three downloaded files. Download the trained model and try loading it in a new app session.

Before submitting the paper, repeat the browser check from a fresh copy of the tagged release. Record `sessionInfo()` and run a real tray with a known ruler length. Compare the overlay and area estimates with manually traced rosettes on representative photos held out from training.

## How it works

### Scale

The app measures the straight-line pixel distance between the two reference clicks and divides by the known length in centimeters. The result is the number of pixels per centimeter. The area represented by one pixel is the square of its calibrated width.

```text
pixels per cm = distance between reference clicks in pixels / reference length in cm
projected area (cm²) = leaf pixel count / (pixels per cm)²
```

For example, at 100 pixels/cm, 10,000 leaf pixels represent 1 cm². The app uses the original image coordinates for calibration and area measurements.

### Learning

The training rectangles provide labeled examples of leaf tissue, soil, and background. The software omits pixels with conflicting labels and samples up to 2,500 pixels per class per training photo. It requires at least 10 usable training pixels per class across all photos. Pixel features include RGB values, hue, saturation, brightness, an excess-green index, and local brightness and contrast. `ranger` fits a 250-tree probability random forest with a fixed default seed of 42.

### Measuring

Inside each user-selected plant rectangle, the model predicts class probabilities for the original image pixels. The highest-probability class determines each pixel's label. The app counts pixels labeled as leaf tissue, converts the count to cm², and marks the counted pixels in the overlay. Each rectangle defines which leaf pixels belong to that plant. The optional fast estimate uses up to 64 trees.

### Statistics

The app summarizes the plants in the selected photo by group. It reports a descriptive mean and standard deviation, a standard error of SD divided by the square root of the sample size, and a two-sided 95% Student's t confidence interval for the group mean. A group with one plant has no estimate of spread or precision.

The **Group comparisons** table runs two-sided Welch t-tests and applies Holm correction to pairwise p-values. These exploratory comparisons assume independent plants. The app exports individual areas for downstream models that incorporate the experimental design. In the accompanying study, counts from the app were used for the area measurements, and the formal genotype comparisons used linear models with tray and genotype as fixed effects and HC3 robust standard errors.

## Limitations

- The result is **visible projected area** in an overhead image. Overlapping leaves hide tissue, and leaf angle or curling changes the projected area. The result is sensitive to camera angle, perspective, and the height of the calibration reference relative to the leaves.
- The classifier depends on the training examples. Lighting, shadows, damaged or pale leaves, algae, and changes in soil or background can affect classification. Review each overlay and validate on independently traced photos before relying on a model for a new experiment.
- Plant assignment is manual and uses non-overlapping rectangles. Overlapping rosettes or neighboring leaves inside a box can make plant-specific area hard to assign.
- The group tests are for a single measured photo. A study with tray, block, or repeated-measure effects needs an analysis that accounts for that design.
- The display can downsample a preview for speed. Full-resolution classification can use substantial memory and take longer for large photos or many plants. Fast mode can change the estimated area.
- The app saves a trained model through **Download model**. Training rectangles and live editing history are session data. For reproducible measurements, keep the original images, the fitted model, the individual CSVs with ROI coordinates, and a record of scale endpoints, reference lengths, package versions, and whether fast mode was used.

## Publishing and citing a release

1. Create a repository under the intended GitHub account or lab organization. A private repository is useful while authorship and reuse terms are being finalized. [Create a GitHub repository](https://docs.github.com/en/repositories/creating-and-managing-repositories/creating-a-new-repository)
2. Upload the files in this folder to the repository root and commit them. Choose a license approved by the code owners and add it as `LICENSE`. Add a `CITATION.cff` with the approved authors and software title. [Upload files](https://docs.github.com/en/repositories/working-with-files/managing-files/adding-a-file-to-a-repository), [Licensing](https://docs.github.com/en/repositories/managing-your-repositorys-settings-and-features/customizing-your-repository/licensing-a-repository), [Citation files](https://docs.github.com/en/repositories/managing-your-repositorys-settings-and-features/customizing-your-repository/about-citation-files)
3. Verify a fresh download using the two checks above. When ready for public access, publish a release with a version tag such as `v1.0.0`. Cite that tagged version in the manuscript. [Create a release](https://docs.github.com/en/repositories/releasing-projects-on-github/managing-releases-in-a-repository)
4. For a DOI, connect the public repository to Zenodo before publishing the release. Cite the DOI of the archived release associated with the paper. [Archive and cite with Zenodo](https://docs.github.com/en/repositories/archiving-a-github-repository/referencing-and-citing-content)
