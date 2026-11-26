`%||%` <- function(x,y) if(is.null(x))y else x
clean_feature <- function(x) {
 labs<-attr(x,'labels');bad<-labs[grepl("don't know|dont know|^dk$|missing|inconsistent|not applicable|not present|refused|flagged|out of plausible|not weighed",names(labs),ignore.case=TRUE)]
 if(is.numeric(x)){z<-num(x);z[z%in%bad]<-NA_real_}else z<-as.character(x)
 if(length(labs)>0){z<-as.character(haven::as_factor(x));z[num(x)%in%bad]<-NA_character_;z<-tolower(trimws(z))}
 if(grepl('^NA([ -]|$)',attr(x,'label')%||%'',ignore.case=TRUE))z[]<-NA
 z
}
numeric_features<-c('b11','bord','v012','v133','v201','v212','v438','v445','v715','v730','mv012','mv133','hv009','hv012','hv013','hv220','hv216','m14','m13','fw104','fw107','fw110')
features <- function(d,vars) {
 o<-data.table(row=seq_len(nrow(d)))
 for(v in intersect(vars,names(d))){
  x<-d[[v]];z<-clean_feature(x)
  if(v%in%numeric_features){z<-num(x);labs<-attr(x,'labels');bad<-labs[grepl("don't know|^dk$|missing|inconsistent|not applicable|not weighed|flagged|not present|refused|out of plausible",names(labs),ignore.case=TRUE)];z[z%in%bad]<-NA_real_;if(grepl('^NA([ -]|$)',attr(x,'label')%||%'',ignore.case=TRUE))z[]<-NA}
  if(v=='v438')z[!is.na(z)&(z<1000|z>2200)]<-NA_real_;if(v=='v445')z[!is.na(z)&(z<1200|z>6000)]<-NA_real_;o[[v]]<-z
 };o[,row:=NULL];o
}
MATV<-c('v106','v501','v714','v130','v131','v701','v190','v025')
HHV<-c('hv009','hv012','hv013','hv219','hv220','hv201','hv205','hv206','hv213','hv214','hv215','hv226','hv216')
design_fields <- function(d,y,p='v') {
 cluster<-getn(d,paste0(p,'021'));cluster[is.na(cluster)]<-getn(d,paste0(p,'001'))[is.na(cluster)]
 st<-getn(d,paste0(p,'022'));if(length(unique(na.omit(st)))<2){st<-getn(d,paste0(p,'024'))*10+getn(d,paste0(p,'025'));log_msg('Documented legacy stratum reconstruction for ',y,' ',p)}
 data.table(year=y,wt=getn(d,paste0(p,'005'))/1e6,psu=key(y,cluster),strata=key(y,st),hh=key(y,getn(d,paste0(p,'001')),getn(d,paste0(p,'002'))),state=state_name(getlab(d,if(p=='hv')'shstate' else 'sstate')),zone=tools::toTitleCase(tolower(getlab(d,paste0(p,'024')))))
}
make_child <- function(y) {
 d<-raw(y,'KR');ir<-raw(y,'IR');d[,mother:=key(y,d$caseid)]
 ir[,mother:=key(y,ir$caseid)];extra<-setdiff(MATV,names(d));d<-join_safe(d,ir[,c('mother',intersect(extra,names(ir))),with=FALSE],'mother','IR')
 if(y==1990){wi<-raw(y,'WI');j<-match(substr(d$caseid,1,12),wi$whhid);d$v190<-wi$wlthind5[j]}
 if(all(is.na(getn(d,'hw70')))&&y%in%c(1990,2003)){
  hw<-raw(y,'HW');if(y==1990){a<-key(d$caseid,getn(d,'midx'));b<-key(hw$hwcaseid,getn(hw,'hwline'))}else{a<-key(substr(d$caseid,1,12),getn(d,'b16'));b<-key(hw$hwhhid,getn(hw,'hwline'))};stopifnot(!anyDuplicated(b));d$hw70<-hw$hc70[match(a,b)]
 }
 o<-cbind(design_fields(d,y),features(d,c(MATV,'b4','b0','bord','b11')))
 o[,`:=`(mother=d$mother,id=key(d$mother,getn(d,'bidx')),alive=getn(d,'b5')==1,age=getn(d,'b19'),maternal_birth_age=(getn(d,'b3')-getn(d,'v011'))/12,first_birth=getn(d,'bord')==1,card=getn(d,'h1'),b16=getn(d,'b16'),birth_cmc=getn(d,'b3'))]
 o[is.na(age),age:=getn(d,'v008')[is.na(o$age)]-getn(d,'b3')[is.na(o$age)]]
 haz<-getn(d,'hw70')/100;haz[haz< -6|haz>6]<-NA;h3<-getn(d,'h3')
 o[,`:=`(haz=haz,stunting=ifelse(is.na(haz),NA_integer_,as.integer(haz< -2)),zero=ifelse(h3%in%0:3,as.integer(h3==0),NA_integer_),facility=ifelse(getn(d,'m15')%in%c(11,12,21,22,23,26,31,32,36),as.integer(getn(d,'m15')%in%c(21,22,23,26,31,32,36)),NA_integer_))]
 h<-raw(y,'HR'); households<-cbind(design_fields(h,y,'hv')[,.(hh)],features(h,HHV)); join_safe(o,households,'hh','household')
}
survey_frame <- function() {
 if(exists('DHS_PSU_FRAME',envir=.GlobalEnv,inherits=FALSE))return(get('DHS_PSU_FRAME',envir=.GlobalEnv))
 u<-unique(rbindlist(lapply(YEARS,function(y)design_fields(raw(y,'IR'),y)[,.(year,psu,strata)])))
 assert_unique(u,'psu','full survey PSU frame');assign('DHS_PSU_FRAME',u,envir=.GlobalEnv);u
}
