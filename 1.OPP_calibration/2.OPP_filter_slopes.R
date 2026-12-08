#####################################################################
### OPP filter: D1 and D2 vs FSC of optimally positioned beads     ###
#####################################################################
# Run from the 1.OPP_calibration folder. Needs only the bead summaries.
#
# For each instrument, the position (FSC, D1, D2) of optimally positioned beads
# of every size is regressed separately for small (<= 1 um) and large (>= 1 um)
# beads. The two lines (slope = "notch", intercept) for D1 and for D2 define the
# OPP filter: a particle is optimally positioned when its D1 and D2 fall below the
# line at its FSC. The 2.5 and 97.5 % prediction bounds are also reported.
#
# 740, 751, 989: oligo and coastal PMT settings are merged by shifting the coastal
#                positions by the mean oligo - coastal difference.
# 130          : one setting; one point per bead size and experiment day.
#
# Input : output/<inst>-summary.csv  (from 1.EVT_beadscoordinate.R / 1b.EVT_beadscoordinate_130.R)
# Output: output/seaflow_filter_slopes.csv, output/<inst>-beadscoordinates.csv,
#         figures/ALL_MERGED_Slopes.png
#####################################################################
library(scales)    # alpha()
library(viridis)   # viridis()

png("figures/ALL_MERGED_Slopes.png", width=12, height=20, unit='in', res=100)
par(mfrow=c(4,2),cex=1.2)

SLOPES <- NULL

for(ins in c(989,751,740,130)){
print(ins)

  if(ins == 130){
    # SeaFlow V2 (130): one PMT setting, no oligo/coastal merging.
    # one point per bead size and experiment day (median of the replicate files).
    ALL <- read.csv("output/130-summary.csv")
    ALL <- subset(ALL, beads > 0)
    DF <- aggregate(cbind(fsc=fsc.med, D1=d1.med, D2=d2.med) ~ size + experiment, data=ALL, FUN=median)
    DF <- DF[order(DF$size), c("fsc","D1","D2","size")]
  }else{

    ALL <- read.csv(paste0("output/",ins,"-summary.csv"))
      ALL$pmt <- 'coastal'
      id <- which((grepl("oligo", ALL$file))==T)
      ALL[id, "pmt"] <- 'oligo'
      ALL$beads.size <- as.numeric(sub("um.evt","",t(data.frame(list(strsplit(as.character(ALL$file),"_"))))[,5], ))
      ALL <- ALL[order(ALL$beads.size),]

       df.o <- subset(ALL, pmt == 'oligo' & beads > 0 & beads.size > 0.18)
       df.c <- subset(ALL, pmt == 'coastal' & beads > 0 & beads.size > 0.18)

       if(ins == 740){
         # [-1]: the 0.3 um beads were not analysed with the coastal setting on 740
         comp.fsc <- mean(df.o$fsc.med[-1] - df.c$fsc.med)
         comp.d1 <- mean(df.o$d1.med[-1] - df.c$d1.med)
         comp.d2 <- mean(df.o$d2.med[-1] - df.c$d2.med)
         }else{
         comp.fsc <- mean(df.o$fsc.med - df.c$fsc.med)
         comp.d1 <- mean(df.o$d1.med - df.c$d1.med)
         comp.d2 <- mean(df.o$d2.med - df.c$d2.med)
       }

    DF <- data.frame(cbind(fsc=c(df.o$fsc.med,df.c$fsc.med+comp.fsc), D1=c(df.o$d1.med,df.c$d1.med+comp.d1),D2=c(df.o$d2.med,df.c$d2.med+comp.d2), size=c(df.o$beads.size,df.c$beads.size)))
    DF <- DF[order(DF$size),]
  }

    write.csv(DF, paste0("output/",ins,"-beadscoordinates.csv"), quote=F, row.names=F)

    slope <- NULL
    for(size in c("small","large")){
      print(size)
      if(size == "small" ) sm <- subset(DF, size <= 1)
      if(size == "large" ) sm <- subset(DF, size >= 1)

      for(param in c("D1","D2")){
        reg <- data.frame(cbind(fsc=sm$fsc, predict(lm(sm[,param] ~ fsc, data=sm), newdata=data.frame(fsc=sm$fsc),interval='predict')))

          for(q in c("fit","lwr","upr")){
            pred <- t(rev(round(lm(reg[,q] ~ fsc, data=reg)$coefficient,3)))
              if(q == "fit") colnames(pred) <- c(paste0("notch.",size,".",param),paste0("intersect.",size,".",param))
              if(q == "lwr") colnames(pred) <- c(paste0("notch.",size,".",param,"_2.5"),paste0("intersect.",size,".",param,"_2.5"))
              if(q == "upr") colnames(pred) <- c(paste0("notch.",size,".",param,"_97.5"),paste0("intersect.",size,".",param,"_97.5"))
            slope <- data.frame(cbind(slope, pred))
          }
        }
      }

      for(param in c("D1","D2")){
        col <- c("red3",rep('grey',2),"red3",rep('grey',2))
        plot(0,0,pch=NA, xlim=c(0,62000), ylim=c(0,62000),main=paste(ins), ylab=paste(param), xlab="FSC")

          s <- grep(param, colnames(slope))
            c <- 1
            for(i in s[seq(1,length(s),by=2)]){
                abline(b=slope[,i],a=slope[,i+1], lwd=2, col=col[c])
                c <- c+1}

                sizes <- sort(unique(DF$size))
                points(DF$fsc, DF[,param], pch=21, bg=alpha(viridis(7),0.5)[match(DF$size, sizes)], cex=2)
                legend("topleft",legend=paste(sizes, "µm beads"), cex=1, pch=21, bty='n',pt.bg=alpha(viridis(7),0.5)[seq_along(sizes)])
              }

  slope <- data.frame(cbind(ins=ins, slope))
  SLOPES <- rbind(SLOPES, slope)

}

dev.off()

write.csv(SLOPES, "output/seaflow_filter_slopes.csv", quote=F, row.names=F)
