# Concept-level historical categories, fixed from source labels before assessing
# the 2024 contrast. Detailed originals remain in the audit table.
historical_category <- function(v,x) {
 z<-tolower(trimws(x));out<-z
 if(v=='v190'){m<-c('lowest quintile'='poorest','second quintile'='poorer','middle quintile'='middle','fourth quintile'='richer','highest quintile'='richest');i<-match(z,names(m));out[!is.na(i)]<-unname(m[i[!is.na(i)]])}
 if(v=='v501'){out[grepl('never',z)]<-'never in union';out[grepl('not living|no longer|separat',z)]<-'separated';out[grepl('^living',z)]<-'cohabiting'}
 if(v=='b0'){out[!is.na(z)]<-ifelse(grepl('single|^0$',z[!is.na(z)]),'single','multiple')}
 map_patterns<-function(patterns){a<-rep('other',length(z));a[is.na(z)]<-NA_character_;used<-is.na(z);for(n in names(patterns)){hit<-!used&grepl(patterns[[n]],z);a[hit]<-n;used[hit]<-TRUE};a}
 if(v=='v130')out<-map_patterns(c(Christian='cathol|christ|protest',Muslim='islam|muslim',Traditional='traditional',None='no religion|none'))
 if(v=='hv201')out<-map_patterns(c(piped='pipe',borehole='bore|tube',unprotected_well='unprotected.*well',protected_well='protected.*well',well_unspecified='well',unprotected_spring='unprotected.*spring',protected_spring='protected.*spring',spring_unspecified='spring',rain='rain',packaged='bottl|sachet',delivered='tanker|cart|truck',surface='river|dam|lake|pond|stream|canal|irrigation'))
 if(v=='hv205')out<-map_patterns(c(flush='flush|pour',vip='ventilat',pit_without_slab='without slab|open pit',pit_with_slab='with slab',pit_unspecified='pit|latrine',compost='compost',bucket='bucket',hanging='hanging',none='no facility|bush|field|no toilet'))
 if(v=='hv213')out<-map_patterns(c(earth='earth|sand|mud|dung',wood='wood|palm',cement='cement',tile='ceramic|tile',vinyl='vinyl|asphalt|linoleum',carpet='carpet'))
 if(v=='hv214')out<-map_patterns(c(natural='bamboo|palm|cane|thatch',earth='mud|earth|adobe',masonry='cement|brick|stone|concrete',wood='wood|plank',metal='metal|iron|zinc'))
 if(v=='hv215')out<-map_patterns(c(natural='thatch|palm|grass',wood='wood|bamboo',metal='metal|iron|zinc|alumin',concrete='cement|concrete',tile='tile'))
 if(v=='hv226')out<-map_patterns(c(electricity='electric',gas='lpg|natural gas|biogas',kerosene='kerosene',charcoal='charcoal',coal='coal|lignite',wood='wood',biomass='crop|straw|grass|dung|shrub',none='no food|no cooking'))
 out
}
harmonise_historical <- function(d) {
 d<-copy(d);vars<-intersect(HISTORICAL,names(d));audit<-list();for(v in vars)if(is.character(d[[v]])){old<-d[[v]];new<-historical_category(v,old);audit[[v]]<-unique(data.table(year=d$year,variable=v,original=old,harmonised=new));d[,(v):=new]}
 mo<-rbindlist(lapply(YEARS,function(y){r<-raw(y,'KR');data.table(id=key(y,r$caseid,getn(r,'bidx')),interview_month=getn(r,'v006'))}));d<-join_safe(d,mo,'id','historical interview month');write_csv(rbindlist(audit),file.path(OUT,'transport','category_harmonisation_crosswalk.csv'));d
}

HISTORICAL <- c('age','b4','b0','bord','b11','maternal_birth_age','first_birth','v106','v501','v714','v130','v131','v701','v190','v025','interview_month',HHV)
run_transport <- function() {
 sap<-'transport';d<-harmonise_historical(cohort('zero'));flow_add(sap,'All eligible zero-dose records',d);tr<-d[year<2024];te<-d[year==2024];flow_add(sap,'Development, 1990–2018',tr);flow_add(sap,'Held-out 2024 test (parallel branch)',te);cohort_table(d,sap)
 # Availability is only the first harmonisation gate. Export actual labels for review.
 a<-rbindlist(lapply(intersect(HISTORICAL,names(d)),function(v)d[,.(variable=v,available=any(!is.na(get(v))),categories=if(is.character(get(v)))paste(sort(unique(na.omit(get(v)))),collapse=' | ')else 'continuous'),by=year]));write_csv(a,file.path(OUT,sap,'historical_harmonisation.csv'));vars<-a[,.(all_rounds=all(available)),by=variable][all_rounds==TRUE,variable];review_missingness(d,vars,sap)
 g<-tree_grid();res<-list();j<-0L
 for(target in c(2008,2013,2018)){tt<-tr[year<target];vv<-tr[year==target];pp<-fit_prep(tt,vars);x<-bake(pp,tt);v<-bake(pp,vv);for(k in seq_len(nrow(g))){log_msg('transport rolling ',target,' configuration ',k,'/',nrow(g));m<-fit_tree(x,tt$y,weights_round(tt),as.list(g[k]));ns<-if(PROFILE=='full')seq(50,1000,50)else 50L;loss<-vapply(ns,function(n)wm((vv$y-predict(m,tree_frame(v),n.trees=n,type='response'))^2,vv$wt),numeric(1));j<-j+1L;res[[j]]<-cbind(g[k],data.table(target=target,config=k,selected_trees=ns[which.min(loss)],brier=min(loss)))}}
 r<-rbindlist(res);r[,rank:=rank(brier,ties.method='average'),by=target];write_csv(r,file.path(OUT,sap,'rolling_tuning.csv'));best<-r[,.(mean_rank=mean(rank)),by=config][which.min(mean_rank),config];cfg<-as.list(g[best]);cfg$trees<-as.integer(round(median(r[config==best,selected_trees])));write_csv(as.data.table(cfg),file.path(OUT,sap,'selected_config.csv'))
 histories<-list(all_history=YEARS[YEARS<2024],recent_2018=2018,recent_2013_2018=c(2013,2018),recent_2008_2018=c(2008,2013,2018));preds<-lapply(histories,function(yrs)predict_tree(train_tree(tr[year%in%yrs],vars,cfg),te));z<-review_report_predictions(te,preds,sap);publication_table(z,sap,'Table_performance','Historical-data value in the 2024 test');final_compare(te,preds$all_history,preds$recent_2018,sap,'All historical rounds minus 2018 only')
 refit_comparison(tr,te,function(a,b)list(predict_tree(train_tree(a,vars,cfg),b),predict_tree(train_tree(a[year==2018],vars,cfg),b)),sap,
                  specification=list(variables=vars,config=cfg,comparison='all_history_minus_2018'))
 save_plot(ggplot(r[config==best],aes(target,brier))+geom_line()+geom_point()+scale_x_continuous(breaks=c(2008,2013,2018))+labs(x='Development validation year',y='Survey-weighted Brier score'),sap,'Figure_rolling_validation')
 # Refresh the previously stale extension reports in the same authorised run.
 run_transport_robustness_extension()
}
# Secondary tests of historical pooling, all specified independently of 2024 Y.
run_transport_robustness_extension <- function() {
 log_msg('transport transport robustness START; reporting includes uncertainty')
 sap<-'transport';d<-harmonise_historical(cohort('zero'));tr<-d[year<2024];te<-d[year==2024];av<-fread(file.path(OUT,sap,'historical_harmonisation.csv'));vars<-av[,.(ok=all(available)),by=variable][ok==TRUE,variable];cfg<-as.list(fread(file.path(OUT,sap,'selected_config.csv'))[1]);base<-predict_tree(train_tree(tr,vars,cfg),te)
 rw<-weights_round(tr)*2^(-(2018-tr$year)/10)
 preds<-list(equal_round=base,recency_10year_half_life=predict_tree(train_tree(tr,vars,cfg,w=rw),te),spline_all=pred_spline_logistic(fit_spline_logistic(tr,vars),te),spline_2018=pred_spline_logistic(fit_spline_logistic(tr[year==2018],vars),te))
 # Freeze a calibration map fitted to the last development round.
 mm<-train_tree(tr[year<2018],vars,cfg);va<-tr[year==2018];lp<-qlogis(predict_tree(mm,va));cal<-glm(va$y~lp,weights=va$wt/mean(va$wt),family=quasibinomial());preds$development_recalibrated<-plogis(coef(cal)[1]+coef(cal)[2]*qlogis(base))
 z<-review_report_predictions(te,preds,sap,'transport_sensitivity');publication_table(z,sap,'Table_transport_sensitivity','Prespecified secondary historical-data comparisons','Recency weighting has a fixed ten-year half-life. The recalibration map is learned in 2018 using predictions trained before 2018, then applied unchanged to the final model. No 2024 outcome selects a setting.')
 contrasts<-rbindlist(lapply(setdiff(names(preds),'equal_round'),function(n)cbind(model=n,paired_ci(te,preds[[n]],base))));contrasts[,q_BH:=p.adjust(p,'BH')];publication_table(contrasts,sap,'Table_transport_sensitivity_contrasts','Secondary Brier contrasts against equal-round pooling','Conditional fixed-model PSU intervals; BH adjustment across this comparison family.')
 # Broader geographic transfer: remove each complete zone from all training years.
 tt<-tr[year>=2003&!is.na(zone)];zones<-intersect(unique(tt$zone),unique(te$zone));geo<-rbindlist(lapply(zones,function(g){v<-te[zone==g];a<-tt[zone!=g];log_msg('transport complete-zone holdout: ',g);p<-predict_tree(train_tree(a,vars,cfg),v);review_prediction_intervals(v,list(zone_holdout=p),sap,paste0('zone_',g),groups=character());cbind(held_zone=g,metrics(v$y,p,v$wt))}));publication_table(geo,sap,'Table_zone_holdout','Secondary complete-zone transfer','Development restricted to 2003 onward for comparable zones. Entire held-out zone removed from every development round; 2024 labels remain evaluation-only.')
 # Ascertain covariate shift with a cross-fitted survey-membership classifier.
 # Equal source/target class mass makes its odds estimate a density ratio.
 q<-copy(d);q[,y:=as.numeric(year==2024)];dw<-numeric(nrow(q));i<-q$year<2024;dw[i]<-.5*weights_round(q[i]);dw[!i]<-.5*q$wt[!i]/sum(q$wt[!i]);f<-folds(q);prob<-rep(NA_real_,nrow(q));shiftcfg<-list(trees=if(PROFILE=='full')200 else 30,depth=2,leaf=50,rate=.03)
 for(k in sort(unique(f))){ix<-which(f!=k);it<-which(f==k);pp<-fit_prep(q[ix],vars);m<-fit_tree(bake(pp,q[ix]),q$y[ix],dw[ix],shiftcfg);prob[it]<-pred_tree(m,bake(pp,q[it]))}
 ratio<-pmin(10,pmax(.1,prob[i]/(1-prob[i])));adapt<-predict_tree(train_tree(tr,vars,cfg,w=weights_round(tr)*ratio),te)
 publication_table(cbind(classifier='source versus unlabeled target',metrics(q$y,prob,dw)),sap,'Table_covariate_shift','Cross-fitted survey-membership discrimination','High discrimination demonstrates covariate-distribution differences, not necessarily concept drift. No health outcome enters this classifier.');publication_table(cbind(model='bounded_density_ratio',metrics(te$y,adapt,te$wt),paired_ci(te,adapt,base)[,.(difference=estimate,lower,upper)]),sap,'Table_transductive_adaptation','Unlabeled-target density-ratio sensitivity','Cross-fitted ratios truncated to 0.1–10; target covariates are used, so this is explicitly transductive. Predictive success does not establish invariance of the conditional outcome model.')
 review_prediction_intervals(te,list(bounded_density_ratio=adapt),sap,'transductive_adaptation',groups=character())
 # Repeat the primary history comparison for the historically comparable HAZ ages.
 s<-harmonise_historical(cohort('stunting'))[age<36];st<-s[year<2024];sv<-s[year==2024];sp<-lapply(list(all=st,recent=st[year==2018]),function(a)predict_tree(train_tree(a,vars,cfg),sv));publication_table(review_report_predictions(sv,sp,sap,'stunting_replication'),sap,'Table_stunting_replication','Secondary stunting replication at ages 0–35 months','The zero-dose-selected configuration is frozen for this replication; this is not an optimised stunting-model comparison.');publication_table(paired_ci(sv,sp$all,sp$recent),sap,'Table_stunting_replication_contrast','Stunting: all history minus recent-only Brier')
 log_msg('transport transport robustness END')
}
