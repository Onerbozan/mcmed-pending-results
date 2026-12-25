# MC-MED v13 - 05: Rubin havuzlama, tum model ciktilari, dogrusallik (LRT), donem etkilesimi, durum sayilari
source("code/03a_helpers.R"); FD <- paste0(CACHE,"fits/"); O <- c("Tum kararlar","Taburculuk","Servis yatisi","Gozlem","Yogun bakim")
g <- function(n,y,i=1) readRDS(sprintf("%s%s__%d__%d.rds",FD,n,y,i))
ms <- unique(sub("__.*","",list.files(FD))); R <- list(); W <- list(); K <- list(); L <- list()
for(n in ms) for(y in 0:4){ I <- if(n=="primary") 1:M else 1; fs <- lapply(I,function(i) g(n,y,i)); e <- sapply(fs,function(f) !is.null(f$err)); if(any(e)){ cat("HATA",n,y,fs[[which(e)[1]]]$err,"\n"); next }
  tv <- grep("^(p_|o_|Xp_)",names(fs[[1]]$b),value=TRUE); if(n=="consult") tv <- union(tv,"o_cons"); r <- pool(fs,tv); r[,`:=`(model=n,y=y,outcome=O[y+1],events=fs[[1]]$nev,rows=fs[[1]]$n,m=length(fs),warn=paste(unique(unlist(lapply(fs,`[[`,"warn"))),collapse=" | "))]; R[[length(R)+1]] <- r
  if(n=="inter") W[[length(W)+1]] <- cbind(y=y,outcome=O[y+1],fs[[1]]$wald)
  if(n=="primary"){ a <- pool(fs,names(fs[[1]]$b)); a[,`:=`(y=y,outcome=O[y+1])]; K[[length(K)+1]] <- a } }
R <- rbindlist(R); fwrite(R,paste0(OUT,"all_models_hr.csv")); fwrite(rbindlist(W),paste0(OUT,"period_interaction_wald.csv")); fwrite(rbindlist(K),paste0(OUT,"primary_full_coefficients.csv"))
for(y in 0:4){ a <- g("linear",y); b <- g("primary",y); k <- length(b$b)-length(a$b); x <- 2*(b$ll[2]-a$ll[2]); L[[y+1]] <- data.table(outcome=O[y+1],df=k,chi2=x,p=pchisq(x,k,lower.tail=FALSE),dAIC=x-2*k) }
print(rbindlist(L)); fwrite(rbindlist(L),paste0(OUT,"linearity_lrt.csv"))
cp <- rd_cp("main"); q <- c(0,120,240,360,1e7); S <- list()
for(k in 1:4){ d <- cp[start<q[k+1]&stop>q[k]]; d[,`:=`(ev=ifelse(stop<=q[k+1],ev,0L),pt=pmin(stop,q[k+1])-pmax(start,q[k]))]
  for(m in c("lab","xr","us","ct","mri")){ d[,s:=ifelse(get(paste0("o_",m))==0,"istenmedi",ifelse(get(paste0("p_",m))==1,"bekleniyor","sonuclandi"))]; S[[length(S)+1]] <- d[,.(donem=c("0-2","2-4","4-6",">6")[k],modalite=m,kisi_saat=round(sum(pt)/60,1),taburculuk=sum(ev==1),servis=sum(ev==2),gozlem=sum(ev==3),yogun_bakim=sum(ev==4)),by=.(durum=s)] } }
S <- rbindlist(S); fwrite(S,paste0(OUT,"events_by_state_period.csv")); print(S[modalite=="mri"])
