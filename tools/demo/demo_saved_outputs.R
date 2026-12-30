# Default quick start: deterministic existing saved-output calculations only.
suppressPackageStartupMessages(library(GDSSGL))
a<-commandArgs(TRUE);if(length(a)!=1)stop('Usage: Rscript demo/demo_saved_outputs.R NEW_OUTPUT_DIR')
out<-a[1];if(dir.exists(out))stop('Refusing to overwrite output directory');dir.create(out,recursive=TRUE)
e<-load_saved_example();t0<-proc.time()['elapsed']
for(m in c('GD','WS')){f<-e$objects[[m]];print(f);s<-summary(f);p<-predict(f,e$test$X,e$test$coords);b<-posterior_components(f,e$grid_coords)
 write.csv(surface_intervals(f,e$grid_coords[c(1,501,1251,2001,2500),],'X3'),file.path(out,paste0(m,'_selected_surface_intervals.csv')),row.names=FALSE)
 write.csv(s$theta,file.path(out,paste0(m,'_scalar_posterior.csv')),row.names=FALSE)
 write.csv(s$allocation,file.path(out,paste0(m,'_allocation.csv')),row.names=FALSE)
 write.csv(data.frame(observed=e$test$y,prediction=p,squared_error=(p-e$test$y)^2),file.path(out,paste0(m,'_predictions.csv')),row.names=FALSE)
 write.csv(data.frame(e$grid_coords,b$u),file.path(out,paste0(m,'_deviation_plot_values.csv')),row.names=FALSE)
 cat(m,'held-out posterior-mean MSPE',format(mean((p-e$test$y)^2),digits=17),'\n')
}
cat('PASS saved-output demo; elapsed seconds',proc.time()['elapsed']-t0,'; no fitting or RNG generation\n')
