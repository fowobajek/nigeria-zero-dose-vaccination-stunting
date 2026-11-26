review_vectors <- function(d) setNames(lapply(names(d),function(n)d[[n]]),names(d))
review_code_files <- function() list.files(ROOT,pattern='[.]R$',full.names=TRUE)
review_archive <- function(files,sap,reason) {
 files<-files[file.exists(files)];if(!length(files))return(invisible(NULL))
 root<-file.path(BASE,'output','superseded',PROFILE,sap);dir.create(root,recursive=TRUE,showWarnings=FALSE)
 dest<-tempfile('review_',tmpdir=root);if(!dir.create(dest))stop('Cannot create review archive')
 for(f in files)if(!file.rename(f,file.path(dest,basename(f))))stop('Cannot archive ',f)
 writeLines(reason,file.path(dest,'reason.txt'));log_msg(sap,' archived ',length(files),' files: ',reason)
}
review_validate_bootstrap <- function(rows,B,targets) {
 x<-copy(as.data.table(rows));required<-c('replicate',targets,'error')
 if(!setequal(names(x),required))stop('Invalid review checkpoint columns')
 if(!is.numeric(x$replicate)||any(!is.finite(x$replicate))||any(x$replicate!=floor(x$replicate)|x$replicate<1|x$replicate>B)||anyDuplicated(x$replicate))stop('Invalid review replicate IDs')
 if(any(!vapply(x[,..targets],is.numeric,logical(1)))||any(is.infinite(as.matrix(x[,..targets]))))stop('Invalid review estimates')
 x<-x[,..required];x[,`:=`(replicate=as.integer(replicate),error=as.character(error))];setorder(x,replicate);x
}
review_bootstrap <- function(sap,tag,point,one,spec,B=B_EVAL,cores=CORES,design_frame=survey_frame()) {
 stopifnot(is.numeric(point),length(point)>0L,!is.null(names(point)),!anyDuplicated(names(point)),
  !any(names(point)%in%c('replicate','error')),length(B)==1L,B>=2,B==floor(B),
  length(cores)==1L,is.finite(cores),cores>=1,cores==floor(cores))
 # Non-estimable original targets are never made reportable by resampling.
 targets<-names(point)[is.finite(point)];if(!length(targets))stop('No estimable review targets')
 signature<-refit_hash(list(version=1L,spec=spec,targets=targets,point=point,seed=SEED,B=B,profile=PROFILE,
  frame=review_vectors(design_frame),code=tools::md5sum(review_code_files()),R=R.version.string,
  one=deparse(one,control='keepInteger')))
 path<-file.path(OUT,sap,paste0(tag,'_bootstrap.rds'));empty<-as.data.table(setNames(c(list(integer()),rep(list(numeric()),length(targets)),list(character())),c('replicate',targets,'error')))
 rows<-empty
 if(file.exists(path)){
  old<-tryCatch(readRDS(path),error=function(e)NULL)
  if(is.list(old)&&identical(old$signature,signature))rows<-tryCatch(review_validate_bootstrap(old$rows,B,targets),error=function(e)NULL)else rows<-NULL
  if(is.null(rows)){review_archive(path,sap,'Review data/code/settings changed or checkpoint invalid');rows<-empty}
 }
 good<-if(nrow(rows))rowSums(is.finite(as.matrix(rows[,..targets])))==length(targets)else logical()
 todo<-setdiff(seq_len(B),rows$replicate[good]);cores<-if(.Platform$OS.type=='windows')1L else max(1L,cores)
 worker<-function(b){
  data.table::setDTthreads(1L);set.seed(SEED+700000L+b)
  err<-NA_character_;v<-tryCatch({z<-one(b);if(!is.numeric(z)||!all(targets%in%names(z)))stop('Review target schema changed');z[targets]},error=function(e){err<<-conditionMessage(e);setNames(rep(NA_real_,length(targets)),targets)})
  if(any(!is.finite(v))&&is.na(err))err<-'One or more targets non-estimable in this replicate'
  as.data.table(c(list(replicate=b),as.list(v),list(error=err)))
 }
 old_threads<-getDTthreads();on.exit(setDTthreads(old_threads),add=TRUE)
 for(batch in split(todo,ceiling(seq_along(todo)/cores))){
  ans<-if(cores==1L)lapply(batch,worker)else parallel::mclapply(batch,worker,mc.cores=cores,mc.set.seed=FALSE)
  ans<-lapply(seq_along(ans),function(j){if(is.data.frame(ans[[j]]))return(ans[[j]]);as.data.table(c(list(replicate=batch[j]),setNames(rep(list(NA_real_),length(targets)),targets),list(error='Worker did not return a result')))})
  rows<-review_validate_bootstrap(rbindlist(c(list(rows[!replicate%in%batch]),ans),use.names=TRUE),B,targets)
  refit_atomic_write(path,function(p)saveRDS(list(signature=signature,rows=rows),p,version=2))
  if(max(batch)%%max(cores,25L)<cores||max(batch)==B)log_msg(sap,' ',tag,' bootstrap ',max(batch),'/',B)
 }
 result<-rbindlist(lapply(names(point),function(k){
  v<-if(k%in%targets)rows[[k]]else numeric();v<-v[is.finite(v)];ok<-is.finite(point[[k]])&&length(v)>=ceiling(.95*B)
  data.table(target=k,estimate=point[[k]],lower=if(ok)quantile(v,.025)else NA_real_,upper=if(ok)quantile(v,.975)else NA_real_,
   successful=length(v),requested=B,interval_status=if(!is.finite(point[[k]]))'point_not_estimable'else if(ok)'pointwise'else'insufficient_refits')
 }))
 write_csv(result,file.path(OUT,sap,paste0(tag,'_intervals.csv')))
 write_csv(rows[,.(replicate,error)],file.path(OUT,sap,paste0(tag,'_bootstrap_diagnostics.csv')))
 invisible(list(intervals=result,rows=rows))
}
review_metric_vector <- function(y,p,w) {
 if(!any(is.finite(w)&w>0))return(setNames(rep(NA_real_,7),c('brier','logloss','auroc','average_precision','prevalence','calibration_intercept','calibration_slope')))
 a<-metrics(y,p,w);unlist(a[,.(brier,logloss,auroc,average_precision,prevalence,calibration_intercept,calibration_slope)],use.names=TRUE)
}
review_prediction_intervals <- function(d,preds,sap,tag='primary',B=B_EVAL,groups=c('state','v190','v106','b4','v025')) {
 groups<-intersect(groups,names(d));cells<-list(overall=seq_len(nrow(d)))
 labels<-data.table(cell='overall',group='overall',level='all')
 for(g in groups)for(v in unique(as.character(d[[g]]))){
  ix<-which(if(is.na(v))is.na(d[[g]])else !is.na(d[[g]])&as.character(d[[g]])==v)
  if(sum(d$y[ix])<20||sum(1-d$y[ix])<20||uniqueN(d$psu[ix])<10)next
  id<-paste0('cell',length(cells)+1L);cells[[id]]<-ix;labels<-rbind(labels,data.table(cell=id,group=g,level=v))
 }
 catalog<-CJ(cell=names(cells),model=names(preds),metric=names(review_metric_vector(d$y,preds[[1]],d$wt)))
 catalog[,target:=paste0('t',seq_len(.N))]
 score<-function(w){
  vals<-list()
  for(cell in names(cells))for(model in names(preds)){
   ix<-cells[[cell]];v<-review_metric_vector(d$y[ix],preds[[model]][ix],w[ix])
   vals[[paste(cell,model,sep='|')]]<-v
  }
  setNames(vapply(seq_len(nrow(catalog)),function(j)vals[[paste(catalog$cell[j],catalog$model[j],sep='|')]][[catalog$metric[j]]],numeric(1)),catalog$target)
 }
 point<-score(d$wt);ans<-review_bootstrap(sap,paste0(tag,'_metric'),point,
  function(b)score(d$wt*rescale_mult(d,SEED+700000L+b)),
  spec=list(data=review_vectors(d[,.(id,year,psu,strata,wt,y)]),cells=cells,predictions=preds,catalog=as.data.frame(catalog)),B=B)
 out<-merge(merge(catalog,ans$intervals,by='target'),labels,by='cell');out[,inference:='Pointwise rescaled PSU interval conditional on fitted predictions; no multiplicity correction']
 write_csv(out,file.path(OUT,sap,paste0(tag,'_metric_intervals.csv')))
 review_scope(sap,paste(tag,'metric uncertainty'),if(all(out$interval_status=='pointwise'))'executed_secondary'else'executed_with_nonestimable_metrics','Pointwise fixed-prediction intervals; sparse original subgroups suppressed. No model-selection or training uncertainty.')
 invisible(out)
}
review_report_predictions <- function(d,preds,sap,tag='primary') {
 z<-report_predictions(d,preds,sap,tag)
 # Fail fast if a future reporting edit reintroduces the n/model scoping bug.
 cal<-fread(file.path(OUT,sap,paste0(tag,'_calibration.csv')))
 sg<-fread(file.path(OUT,sap,paste0(tag,'_subgroups.csv')))
 if(!setequal(cal$model,names(preds))||!setequal(sg$model,names(preds))||anyDuplicated(sg[,.(model,group,level)]))stop('Prediction reporting labels are invalid')
 if(any(cal[,.(n=sum(n)),by=model]$n!=nrow(d)))stop('Calibration denominators do not reconcile')
 review_prediction_intervals(d,preds,sap,tag);z
}
review_missingness <- function(d,vars,sap) {
 missing_table(d,vars,sap)
 a<-rbindlist(lapply(intersect(vars,names(d)),function(v){
  x<-d[[v]];miss<-if(is.numeric(x))!is.finite(x)else is.na(x)
  structural<-if(v=='b11'&&'first_birth'%in%names(d))miss&d$first_birth%in%TRUE else rep(FALSE,nrow(d))
  data.table(year=d$year,missing=miss,structural=structural)[,.(variable=v,n=.N,missing=sum(missing),
   structural_first_birth=sum(structural),unclassified_missing=sum(missing&!structural),all_missing=all(missing)),by=year]
 }))
 a[,interpretation:=ifelse(variable%in%c('h31b','h31c','m13','m14'),'Questionnaire routing may explain missingness; unclassified is not automatically item nonresponse',
  ifelse(all_missing,'Entire round unavailable in this analytic cohort; questionnaire/design reason must be verified','First-birth interval is structural; other missingness is not assumed random'))]
 publication_table(a,sap,'Table_missingness_applicability','Covariate missingness and applicability',
  'Only missing preceding intervals in identified first births are automatically classified as structural. Other routing/design causes are not guessed. Primary encoding uses training medians plus indicators or categorical missing levels; no full-cohort imputation is used.')
}

review_scope <- function(...) invisible(NULL)
html_escape <- function(x) {x<-gsub('&','&amp;',as.character(x),fixed=TRUE);x<-gsub('<','&lt;',x,fixed=TRUE);gsub('>','&gt;',x,fixed=TRUE)}
publication_table <- function(d,sap,name,title,note='') {
 write_csv(d,file.path(OUT,sap,paste0(name,'.csv')));x<-copy(as.data.table(d));for(v in names(x))if(is.numeric(x[[v]]))x[,(v):=ifelse(is.na(get(v)),'—',formatC(get(v),format='fg',digits=4))]
 h<-paste0('<!doctype html><meta charset="utf-8"><style>body{font:14px Georgia;margin:40px;max-width:1300px}table{border-collapse:collapse;width:100%;font-size:12px}th,td{padding:7px;text-align:left;vertical-align:top}th{border-top:2px solid;border-bottom:1px solid}tr:last-child td{border-bottom:2px solid}caption{text-align:left;font-weight:bold;padding:12px 0}.note{font-size:12px}</style><h1>',html_escape(title),'</h1>',if(PROFILE=='integration')'<p><b>INTEGRATION RUN — NOT FINAL INFERENCE</b></p>'else'',knitr::kable(x,format='html',escape=TRUE),'<p class="note">',html_escape(note),'</p>')
 writeLines(h,file.path(OUT,sap,paste0(name,'.html')))
 writeLines(as.character(knitr::kable(x,format='latex',booktabs=TRUE,escape=TRUE,caption=title)),file.path(OUT,sap,paste0(name,'.tex')))
}
cohort_table <- function(d,sap) {
 a<-d[,.(children=.N,events=sum(y),PSUs=uniqueN(psu),states=uniqueN(na.omit(state)),effective_n=neff(wt),weighted_percent=100*wm(y,wt)),by=year]
 publication_table(a,sap,'Table_1_cohort','Analytic cohort by survey round','Effective n is the Kish weight-only effective sample size; it does not include design effects from clustering. Counts are unweighted; proportions are survey weighted.')
}
missing_table <- function(d,vars,sap) {
 z<-rbindlist(lapply(intersect(vars,names(d)),function(v)d[,.(variable=v,n=.N,missing=sum(is.na(get(v))),percent_missing=100*mean(is.na(get(v)))),by=year]));write_csv(z,file.path(OUT,sap,'covariate_missingness.csv'))
}
final_compare <- function(d,p1,p0,sap,label) {z<-paired_ci(d,p1,p0);z[,comparison:=label];publication_table(z,sap,'Table_primary_contrast','Prespecified primary contrast','Negative Brier difference favours the first model. Interval conditions on fitted models. Training-refit intervals are separate. Integration output is not suitable for submission.');z}
# Evaluate all predeclared training runs without using target outcomes for selection.
