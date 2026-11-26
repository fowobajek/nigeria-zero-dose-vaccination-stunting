# Render the four manuscript figures from aggregate CSV exports.
# Rscript plot_transport_figures.R path/to/aggregate_csvs path/to/figures
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("Supply the aggregate CSV directory and figure output directory.")
input <- normalizePath(args[1], mustWork = TRUE)
output <- args[2]
dir.create(output, showWarnings = FALSE, recursive = TRUE)
read_result <- function(name) read.csv(file.path(input, paste0(name, ".csv")), check.names = FALSE)
comma <- function(x) formatC(x, digits = 0, big.mark = ",", format = "f")
ink <- "#203943"
blue <- "#106481"
orange <- "#A95430"
green <- "#266F5E"
muted <- "#576D75"
gridline <- "#DAE3E5"
roll <- read_result("rolling_tuning")
selected_settings <- read_result("selected_config")
chosen <- subset(roll, rate == selected_settings$rate & depth == selected_settings$depth & leaf == selected_settings$leaf)
roll_years <- sort(unique(roll$target))
stopifnot(nrow(chosen) == 3L, length(unique(chosen$config)) == 1L,
          all(table(roll$target) == 18L), nrow(selected_settings) == 1L)
cohort <- read_result("Table_1_cohort")
flow <- read_result("cohort_flow")
stopifnot(sum(cohort$children) == flow$n[1], sum(cohort$events) == flow$events[1],
          all(colSums(flow[2:3,c("n","psus","events")]) == unlist(flow[1,c("n","psus","events")])))

draw_flow <- function(){
  par(mar = rep(0.25, 4), xaxs = "i", yaxs = "i")
  plot.new()
  plot.window(xlim = c(0,1), ylim = c(0,1))
  interval_box <- function(x,y,width,height,title,count,psus,events,fill){
    rect(x-width/2,y-height/2,x+width/2,y+height/2,
         border = muted, col = fill, lwd = 1)
    text(x,y+0.075,title,font = 2,col = ink,cex = 1.10)
    text(x,y, paste0(comma(count)," children in ",comma(psus)," sampling units"),col=ink,cex=0.96)
    text(x,y-0.072, paste0(comma(events)," with zero-dose status"),col=ink,cex=0.96)
  }
  segments(0.5,0.625,0.5,0.49,col=muted,lwd=1.3)
  segments(0.25,0.49,0.75,0.49,col=muted,lwd=1.3)
  for (x in c(0.25,0.75)) arrows(x,0.49,x,0.38,length=0.07,col=muted,lwd=1.3)
  interval_box(.5,.77,.84,.28,"Children aged 12–23 months with classifiable first-dose status",
               flow$n[1],flow$psus[1],flow$events[1],"#E5F0F3")
  interval_box(.25,.23,.47,.28,"Development: five rounds, 1990–2018",
               flow$n[2],flow$psus[2],flow$events[2],"#F3F7F8")
  interval_box(.75,.23,.47,.28,"Temporal evaluation: 2024",
               flow$n[3],flow$psus[3],flow$events[3],"#F3F7F8")
}

draw_rolling <- function(){
  par(mar=c(4.4,5.5,.7,.8),mgp=c(3.6,.65,0), tcl=-.23)
  lim <- range(roll$brier)
  ticks <- pretty(lim, n=5)
  plot(NA,xlim=c(2006.2,2019.8),ylim=range(ticks),axes=FALSE,
       xlab="Development validation survey",ylab="Survey-weighted Brier score",col.lab=ink)
  abline(h=ticks,col=gridline,lwd=.8)
  axis(1,at=roll_years,labels=roll_years,col=muted,col.axis=ink)
  axis(2,at=ticks,las=1,col=muted,col.axis=ink)
  for (year in roll_years) {
    candidates <- subset(roll,target==year & config != chosen$config[1])
    # Small horizontal offsets distinguish overlapping scores in the same survey.
    offsets <- seq(-.54,.54,length.out=nrow(candidates))
    points(year+offsets,candidates$brier,pch=21,bg="#BDCFD3",col="#809599",cex=.93)
  }
  lines(chosen$target,chosen$brier,col=blue,lwd=2)
  points(chosen$target,chosen$brier,pch=23,bg=blue,col=blue,cex=1.35)
  legend("topleft",c("Selected configuration","Other candidates"),pch=c(23,21),
         pt.bg=c(blue,"#BDCFD3"),col=c(blue,"#809599"),bty="n",text.col=ink,cex=.86)
}

draw_calibration <- function(){
  primary <- read_result("primary_calibration")
  sensitive <- read_result("transport_sensitivity_calibration")
  stunt <- read_result("stunting_replication_calibration")
  spec <- data.frame(
    model=c("all_history","recent_2008_2018","recent_2013_2018","recent_2018","equal_round","recency_10year_half_life","spline_all","spline_2018","development_recalibrated","all","recent"),
    title=c("All five rounds","2008–2018","2013–2018","2018 only","Equal-round boosting","Recency weighting","All-round spline model","2018 spline model","2018 recalibration map","All five rounds","2018 only"),
    group=c(rep(1,4),rep(2,5),rep(3,2)))
  datasets <- list(primary,sensitive,stunt)
  stopifnot(nrow(primary)==40L,nrow(sensitive)==50L,nrow(stunt)==20L)
  colours <- c(blue,orange,green)
  par(mfrow=c(4,3),mar=c(1.35,1.8,1.25,.35),oma=c(2.2,2.1,.25,.25),
      mgp=c(1.4,.4,0),tcl=-.2,cex=1)
  for(i in seq_len(nrow(spec))){
    g <- spec$group[i]
    a <- datasets[[g]]
    a <- a[a$model==spec$model[i],]
    stopifnot(nrow(a)==10, sum(a$n)==if(g==3)5747L else 4914L)
    a <- a[order(a$predicted),]
    plot(NA,xlim=c(0,1),ylim=c(0,1),asp=1,axes=FALSE,xlab="",ylab="")
    abline(h=.5,v=.5,col="#ECF1F2",lwd=.6)
    abline(0,1,lty=2,col="#7C8C90",lwd=.9)
    lines(a$predicted,a$observed,col=colours[g],lwd=1.55)
    points(a$predicted,a$observed,col=colours[g],pch=16,cex=.68)
    ticks <- c(0,.5,1)
    axis(1,at=ticks,labels=c("0","0.5","1"),cex.axis=.78,col=muted,col.axis=ink)
    axis(2,at=ticks,labels=c("0","0.5","1"),cex.axis=.78,col=muted,col.axis=ink,las=1)
    title(main=paste0(LETTERS[i],". ",spec$title[i]),cex.main=.83,col.main=ink,line=.12,adj=.5)
  }
  plot.new()
  legend("center", c("Zero-dose: training window","Zero-dose: sensitivity","Stunting: replication"),
         pch=16,col=colours,bty="n",cex=.72,text.col=ink)
  mtext("Survey-weighted mean predicted probability",side=1,outer=TRUE,line=.65,cex=.98,col=ink)
  mtext("Survey-weighted observed proportion",side=2,outer=TRUE,line=.65,cex=.98,col=ink)
}

draw_contrasts <- function(){
  labels <- c("Zero-dose vaccination","Stunting","Recency weighting","All-round spline model",
              "2018 spline model","2018 recalibration map","Density-ratio weighting")
  take <- function(x) x[,c("estimate","lower","upper"),drop=FALSE]
  trans <- read_result("Table_transductive_adaptation")
  trans$estimate <- trans$difference
  s <- read_result("Table_transport_sensitivity_contrasts")
  models <- c("recency_10year_half_life","spline_all","spline_2018","development_recalibrated")
  s <- s[match(models,s$model),]
  data <- rbind(take(read_result("Table_primary_contrast")),take(read_result("Table_stunting_replication_contrast")),take(s),take(trans))
  stopifnot(nrow(data)==7, all(data$lower<=data$estimate),all(data$estimate<=data$upper))
  pos <- c(8,7,5,4,3,2,1)
  par(mar=c(3.8,1,1,.55),mgp=c(2.4,.55,0),tcl=-.25)
  plot.new();plot.window(xlim=c(-.058,.027),ylim=c(.5,9.35),xaxs="i",yaxs="i")
  ticks <- seq(-.02,.02,.01)
  for(t in ticks)segments(t,.6,t,8.5,col=if(t==0)muted else gridline,lty=if(t==0)2 else 1)
  text(-.057,9,"All historical rounds minus 2018 only",adj=0,font=2,col=ink,cex=.95)
  text(-.057,6,"Alternative model minus all-round boosting (zero-dose)",adj=0,font=2,col=ink,cex=.95)
  text(-.057,pos,labels,adj=0,col=ink,cex=.91)
  colours <- c(blue,green,rep(orange,5))
  segments(data$lower,pos,data$upper,pos,col=colours,lwd=2)
  segments(data$lower,pos-.09,data$lower,pos+.09,col=colours,lwd=1)
  segments(data$upper,pos-.09,data$upper,pos+.09,col=colours,lwd=1)
  points(data$estimate,pos,pch=21,bg=colours,col="white",cex=1.3,lwd=.8)
  axis(1,at=ticks,labels=sprintf("%.2f",ticks),col=muted,col.axis=ink,cex.axis=.9)
  mtext("Difference in survey-weighted Brier score",side=1,line=2.15,at=.0002,col=ink,cex=.92)
}

render <- function(id,width,height,draw){
  name <- file.path(output,paste0("Fig",id))
  for (format in c("pdf","png")){
    if (format=="pdf") grDevices::cairo_pdf(paste0(name,".pdf"),width,height,pointsize=10,family="sans")
    else grDevices::png(paste0(name,".png"),width=width,height=height,units="in",res=400,
                        pointsize=10,type="cairo",bg="white")
    tryCatch(draw(),finally=grDevices::dev.off())
  }
}
render(1,7.4,3.0,draw_flow)
render(2,6.2,3.55,draw_rolling)
render(3,7.1,7.0,draw_calibration)
render(4,7.3,4.8,draw_contrasts)
