# Draw the README example from the installed saved fit. Run in a clean process.
options(GDSSGL.allow_sampling = FALSE)
if (nzchar(Sys.getenv("GDSSGL_RUN_AUTHORIZED_FIT"))) stop("Remove the fitting flag before starting")
args <- commandArgs(TRUE)
if (length(args) != 2L) stop("Usage: Rscript --vanilla tools/plot_example.R LIBRARY NEW_PNG")
if (file.exists(args[2L]) || !dir.exists(dirname(args[2L]))) stop("Choose a new PNG path")
lib <- normalizePath(args[1L], mustWork = TRUE)
suppressPackageStartupMessages(library(GDSSGL, lib.loc = lib))
stopifnot(identical(normalizePath(find.package("GDSSGL")), file.path(lib, "GDSSGL")))
e <- load_saved_example()
xy <- e$train$coords
z <- posterior_components(e$objects$GD, xy)
keys <- c("X1", "X3")
ix <- match(keys, names(z$theta))
dev <- z$u[, ix, drop = FALSE]
rms <- sqrt(colMeans(dev^2))
lim <- 2.1
stopifnot(nrow(xy) == 700L, max(abs(colMeans(dev))) < 1e-10,
          max(abs(dev)) <= lim, all(xy >= 0 & xy <= 1))
pal <- hcl.colors(201, "Blue-Red 3")
library(grDevices)
png(args[2L], width = 1820, height = 1008, res = 180, pointsize = 12,
    bg = "white", type = if (capabilities("cairo")) "cairo" else getOption("bitmapType"))
par(family = "sans", mar = rep(0, 4), xaxs = "i", yaxs = "i", fg = "#263542",
    col.axis = "#344654", col.main = "#172B39")
plot.new()
plot.window(xlim = c(0, 1), ylim = c(0, 1))
for (j in seq_along(keys)) {
  x0 <- c(.052, .55)[j]
  w <- .398
  h <- w * 1820/1008
  y0 <- .134
  x1 <- x0+w
  text(x0,.958, sprintf("%s    Average slope  %.3f",keys[j],z$theta[ix[j]]),
       adj = 0, font = 2, cex = 1.16)
  text(x0,.902,sprintf("RMS of fitted deviations  %.3f",rms[j]),
       adj = 0,col = "#415263",cex = .95)
  rect(x0,y0,x1,y0+h,border = "#BCC7CD")
  idx <- 1L + round(100*(1+dev[,j]/lim))
  points(x0+w*xy[,1],y0+h*xy[,2],pch = 21,bg = pal[idx],col = "#30394570", lwd = .68,cex = .94)
}
edges <- seq(.285,.715,length.out = length(pal)+1L)
rect(head(edges,-1L),.068,tail(edges,-1L),.094,col = pal,border = NA)
ticks <- (-2:2)
text(.5+.215*ticks/lim,.035,labels = ticks,cex = .84)
text(.267,.082,"Deviation",font = 2,adj = 1,cex = .9)
dev.off()
print(data.frame(predictor = keys, theta = z$theta[ix], rms = rms,
                 minimum = apply(dev,2,min),maximum = apply(dev,2,max)),digits = 12)
