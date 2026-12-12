# As run_pipeline.R: plots not saved explicitly go to a null pdf device rather
# than Rplots.pdf in the working directory, which is read-only in the image.
options(device = function(...) grDevices::pdf(NULL))
