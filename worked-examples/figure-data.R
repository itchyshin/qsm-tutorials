source("models.R")
source("rotation.R")
args <- commandArgs(TRUE)
if (!length(args)) stop("Supply wash or food.")
a <- read_map(args[1])
prefix <- paste0("results/",a$map,"-adjusted")
u <- readRDS(paste0(prefix,".rds"))
L <- rotate_reference(a,u)
Z <- if (a$map=="wash") wash_scores(u$B,L) else food_scores(a,u,L)
colnames(Z) <- colnames(L)
V <- u$S+diag(nrow(u$S))
write.csv(data.frame(item=rownames(L),L,communality=1-1/diag(V)),
          paste0(prefix,"-loadings.csv"),row.names=FALSE)
write.csv(Z,paste0(prefix,"-scores.csv"),row.names=FALSE)
write.csv(cov2cor(V),paste0(prefix,"-correlations.csv"))
if (a$map=="food") {
  year <- 2018+10*a$x
  d <- data.frame(year=round(year),food=a$Y[,1],emissions=a$Y[,3])
  d <- subset(d,year %in% 2015:2020)
  print(aggregate(emissions~year+food,d,function(x)c(coded=sum(x),articles=length(x))))
  years <- 2015:2020
  write.csv(data.frame(year=years,t(vapply(years,function(y) focal(a,u,y),numeric(2)))),
            paste0(prefix,"-probabilities.csv"),row.names=FALSE)
  dir.create("food-quadrature",showWarnings=FALSE)
  write.csv(data.frame(x=a$x,a$Y),"food-quadrature/food.csv",row.names=FALSE)
  write.csv(L,"food-quadrature/model3.csv",row.names=FALSE)
  eta <- outer(rep(1,nrow(a$Y)),u$b[1:11])+outer(a$x,u$b[12:22])
  write.csv(cbind(a$x,eta),"food-quadrature/eta.csv",row.names=FALSE)
} else {
  d <- data.frame(inclusion=a$x,knowledge=a$Y[,a$pair[1]],service=a$Y[,a$pair[2]])
  print(aggregate(service~inclusion,subset(d,knowledge==1),function(x)c(coded=sum(x),studies=length(x))))
  print(focal(a,u))
}
