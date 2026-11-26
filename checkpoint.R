refit_hash <- function(x) {
 p<-tempfile(fileext='.rds');on.exit(unlink(p));saveRDS(x,p,version=2,compress=FALSE)
 unname(tools::md5sum(p))
}
refit_signature <- function(train,test,fit_predict,specification,B) {
 if(!is.list(specification)||!all(c('variables','config','comparison')%in%names(specification)))stop('Explicit refit specification is required')
 cols<-unique(c('id','year','psu','strata','y','wt',unlist(specification$variables,use.names=FALSE)))
 snapshot<-function(d){v<-intersect(cols,names(d));setNames(lapply(v,function(n) d[[n]]),v)}
 methods<-c('refit_comparison','fit_prep','bake','tree_frame','fit_tree','pred_tree','train_tree','predict_tree','weights_round','rescale_mult','survey_frame','wm','clamp')
 code<-lapply(setNames(methods,methods),function(n)deparse(get(n,mode='function'),control='keepInteger'))
 frame<-copy(survey_frame());frame<-frame[year%in%unique(c(train$year,test$year)),.(year,psu,strata)]
 # Preserve frame order: it determines which PSU receives each random draw.
 refit_hash(list(version=1L,train=snapshot(train),test=snapshot(test),frame=as.data.frame(frame),
  specification=specification,seed=SEED,B=B,profile=PROFILE,R=R.version.string,RNG=RNGkind(),
  packages=vapply(c('data.table','gbm'),function(p)as.character(utils::packageVersion(p)),character(1)),
  methods=code,fit_predict=deparse(fit_predict,control='keepInteger')))
}
validate_refit_checkpoint <- function(r,B) {
 r<-copy(as.data.table(r))
 if(!all(c('replicate','estimate','error')%in%names(r)))stop('Missing checkpoint columns')
 if(!is.numeric(r$replicate)||!is.numeric(r$estimate)||anyNA(r$replicate)||
    any(r$replicate!=floor(r$replicate)|r$replicate<1|r$replicate>B)||anyDuplicated(r$replicate))stop('Invalid or duplicate bootstrap IDs')
 if(any(is.infinite(r$estimate)))stop('Infinite checkpoint estimates')
 r[,replicate:=as.integer(replicate)];r[,error:=as.character(error)];setorder(r,replicate);r
}
refit_atomic_write <- function(path,writer) {
 tmp<-tempfile(pattern='.refit_',tmpdir=dirname(path));on.exit(unlink(tmp))
 writer(tmp)
 if(!file.rename(tmp,path))stop('Cannot atomically replace checkpoint: ',path)
 invisible(path)
}
write_refit_checkpoint <- function(r,path,B) {
 r<-validate_refit_checkpoint(r,B)
 refit_atomic_write(path,function(p)fwrite(r,p,na='NA'))
}
prepare_refit_checkpoint <- function(path,signature,B,sap,tag) {
 stamp<-paste0(path,'.signature');interval<-file.path(dirname(path),paste0(tag,'_refit_interval.csv'))
 empty<-data.table(replicate=integer(),estimate=numeric(),error=character())
 exists_any<-any(file.exists(c(path,stamp,interval)))
 recorded<-if(file.exists(stamp))tryCatch(readLines(stamp,warn=FALSE),error=function(e)character())else character()
 r<-NULL;reason<-NULL
 if(exists_any){
  if(!file.exists(path)||!identical(recorded,signature))reason<-'missing or incompatible provenance'
  else r<-tryCatch(validate_refit_checkpoint(fread(path,colClasses=list(integer='replicate',numeric='estimate',character='error'),na.strings='NA'),B),error=function(e){reason<<-conditionMessage(e);NULL})
 }
 if(!is.null(reason)){
  root<-file.path(BASE,'output','superseded',PROFILE,sap);dir.create(root,recursive=TRUE,showWarnings=FALSE)
  archive<-tempfile(pattern=paste0(tag,'_refit_',format(Sys.time(),'%Y%m%dT%H%M%S'),'_'),tmpdir=root)
  if(!dir.create(archive))stop('Cannot create checkpoint archive')
  for(f in c(path,stamp,interval))if(file.exists(f)&&!file.rename(f,file.path(archive,basename(f))))stop('Cannot archive ',f)
  writeLines(reason,file.path(archive,'reason.txt'));log_msg(sap,' archived refit checkpoint: ',reason,'; ',archive)
 }
 if(is.null(r))r<-empty
 # Invalidate the previous interval before a resumed or fresh attempt.
 if(file.exists(interval)&&unlink(interval)!=0L)stop('Cannot invalidate previous refit interval')
 refit_atomic_write(stamp,function(p)writeLines(signature,p))
 r
}
