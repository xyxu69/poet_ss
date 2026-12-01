# Training-only selection of the SS pilot used by one-step Tyler covariance fits.
# The four pilot thresholds are compared by profiling the auxiliary reconstruction
# threshold and radial Huber multiplier under ordinary covariance-Frobenius risk.
# Only the selected SS pilot enters the subsequent, separate outer shape and
# scale selections. No sample truth, historical results or scenario is an input.
# All row indices here are relative to the supplied training matrix.

.covariance_pilot_hash <- function(x) digest::digest(x, algo='sha256')

.covariance_pilot_huber <- function(q, h) {
  stopifnot(length(q)>=2L, all(is.finite(q)), all(q>=0),
    length(h)==1L, is.finite(h), h>0)
  H <- h*length(q)^(2/2.1)
  s <- huber_location(q,H)
  if(length(s)!=1L || !is.finite(s) || s<=0)stop('Invalid joint-covF radial scale')
  list(scale=s,H=H,huber_c=h)
}

.covariance_pilot_splits <- function(splits, n) {
  if(!is.list(splits) || !length(splits))stop('Empty covariance validation splits')
  valid <- function(v,minimum) is.numeric(v) && length(v)>=minimum &&
    all(is.finite(v)) && all(v==as.integer(v)) && all(v>=1L & v<=n) && !anyDuplicated(v)
  for(i in seq_along(splits)) {
    sp <- splits[[i]]
    if(!valid(sp$train,3L) || !valid(sp$validation,2L) ||
       length(intersect(sp$train,sp$validation)))stop('Invalid/disjointness failure in covariance split ',i)
    if(is.null(sp$repeat_id))sp$repeat_id<-1L
    if(is.null(sp$fold))sp$fold<-i
    splits[[i]]<-sp
  }
  splits
}

.covariance_pilot_tyler <- function(X, raw, base, Cp, m, cfg) {
  N<-nrow(X);d<-ncol(X);D<-sweep(X,2,raw$center)
  if(!is.null(base$covariance_chol))
    den<-colSums(forwardsolve(t(base$covariance_chol),t(D))^2)
  else if(!is.null(base$precision))den<-quadratic_rows(D,base$precision)
  else stop('SS base has neither Cholesky factor nor precision')
  if(any(!is.finite(den)|den<=0))stop('Invalid one-step Tyler denominator')
  W<-D/sqrt(den);T<-sym(crossprod(W)*d/N);kappa<-sum(diag(T))/d
  if(!is.finite(kappa)||kappa<=0)stop('Invalid one-step Tyler trace calibration')
  S<-T/kappa;mm<-resolve_m(S,X,m,cfg)
  orth<-resid<-NA_real_
  if(N<d) {
    factor<-d/(N*kappa);eg<-eigen(sym(tcrossprod(W)*factor),symmetric=TRUE)
    vals<-eg$values[seq_len(mm)]
    if(any(vals<=0))stop('Nonpositive Gram factor eigenvalue')
    vecs<-sweep(crossprod(W,eg$vectors[,seq_len(mm),drop=FALSE]),2,sqrt(vals/factor),'/')
    orth<-max(abs(crossprod(vecs)-diag(mm)))
    resid<-max(abs(S%*%vecs-sweep(vecs,2,vals,'*')))/max(1,max(vals))
    if(orth>1e-8||resid>1e-8)stop('Exact Gram eigenpair reconstruction failed')
    ee<-list(values=vals,vectors=vecs)
  } else ee<-eigen_top(S,mm)
  if(any(ee$values<=0))stop('Nonpositive Tyler leading eigenvalue')
  L<-tcrossprod(sweep(ee$vectors,2,sqrt(ee$values),'*'))
  list(method='TME',matrix=S,values=ee$values,vectors=ee$vectors,residual=sym(S-L),
    center=raw$center,m=mm,n_effective=N,radial_values=kappa*den/d,covariance_scale=NULL,
    diagnostics=list(pilot_C=Cp,kappa=kappa,tyler_updates=1L,
      inner_linear_algebra='triangular solves and exact Gram eigenpairs',
      gram_orthogonality_error=orth,gram_eigen_residual=resid))
}

.covariance_pilot_shape_stats <- function(pp,D,cfg,V) {
  # Keep exactly the production residual-PD and full-shape Cholesky checks.
  # No inverse is needed by the covariance Frobenius score.
  fit<-fit_from_pilot(pp,D,'scatter',cfg,need_precision=FALSE)
  S<-fit$shape
  list(sum_S_squared=sum(S*S),tr_S_validation=sum(S*V),
    shape_trace=sum(diag(S)),shape_hash=.covariance_pilot_hash(S))
}

select_covariance_pilot <- function(X,m,cfg,seed,splits=NULL) {
  started<-proc.time()[3L];X<-assert_matrix(X);n<-nrow(X);d<-ncol(X)
  method<-'TME'
  if(length(seed)!=1L||!is.finite(seed))stop('Invalid joint covariance seed')
  if(is.null(splits))splits<-cv_splits(n,cfg$cv$pilot_folds,cfg$cv$pilot_repeats,seed,
    isTRUE(cfg$.time_order),cfg$cv$portfolio_gap)
  splits<-.covariance_pilot_splits(splits,n)
  if(length(cfg$cv$C_grid)!=15L || !identical(as.integer(cfg$cv$local_refine_points),2L))
    stop('Covariance pilot selection requires the declared 15+2 reconstruction grid')
  if(length(cfg$cv$pilot_C_grid)<8L)stop('Four declared pilot coordinates are unavailable')
  pgrid<-sort(unique(as.numeric(cfg$cv$pilot_C_grid[5:8])))
  if(length(pgrid)!=4L||any(!is.finite(pgrid)|pgrid<=0))stop('Invalid fixed four-point pilot grid')
  hgrid<-seq(.3,1,length.out=10L)
  input_hash<-.covariance_pilot_hash(X);global_rows<-seq_len(n)
  train<-lapply(splits,function(sp)X[sp$train,,drop=FALSE])
  validation<-lapply(splits,function(sp)X[sp$validation,,drop=FALSE])
  validation_cov<-lapply(validation,function(V){Z<-sweep(V,2,colMeans(V));sym(crossprod(Z)/(nrow(V)-1L))})
  fold_hashes<-data.frame(split_id=seq_along(splits),
    training_hash=vapply(train,.covariance_pilot_hash,''),validation_hash=vapply(validation,.covariance_pilot_hash,''),
    validation_covariance_hash=vapply(validation_cov,.covariance_pilot_hash,''))
  fold_rows<-lapply(splits,function(sp)list(training_global_rows=global_rows[sp$train],
    validation_global_rows=global_rows[sp$validation]))
  stopifnot(all(vapply(fold_rows,function(z)!length(intersect(z$training_global_rows,z$validation_global_rows)),TRUE)))
  raw<-lapply(train,function(z)tryCatch(ss_raw(z,m,cfg),error=function(e)e))
  last<-vector('list',length(splits));last_profile<-NULL
  pilots_built<-pilot_reuses<-profile_reuses<-shape_score_reuses<-0L
  profiles<-list()
  for(pi in seq_along(pgrid)) {
    Cp<-pgrid[pi];reused<-rep(FALSE,length(splits))
    pilots<-lapply(seq_along(splits),function(i)tryCatch({
      rr<-raw[[i]];if(inherits(rr,'error'))stop(conditionMessage(rr))
      R<-soft_residual(rr$residual,Cp,threshold_rate('SS',nrow(train[[i]]),d),cfg$numerics$eig_floor)
      old<-last[[i]]
      if(!is.null(old)&&identical(R,old$residual)) {
        reused[i]<<-TRUE;pilot_reuses<<-pilot_reuses+1L
        pp<-old$pilot;pp$diagnostics$pilot_C<-Cp;return(pp)
      }
      # SS 'scatter' and 'hybrid_scatter' have identical matrices; scatter
      # additionally retains a Cholesky factor needed for triangular solves.
      base<-fit_from_pilot(rr,Cp,'scatter',cfg,need_precision=FALSE)
      pp<-.covariance_pilot_tyler(train[[i]],rr,base,Cp,m,cfg)
      last[[i]]<<-list(residual=R,pilot=pp);pilots_built<<-pilots_built+1L;pp
    },error=function(e)e))
    if(all(reused)&&!is.null(last_profile)&&!length(last_profile$pilot_failed_folds)) {
      pr<-last_profile;pr$pilot_C<-Cp;pr$details$pilot_C<-Cp;pr$summary$pilot_C<-Cp
      if(!is.null(pr$coarse_summary))pr$coarse_summary$pilot_C<-Cp
      pr$exact_profile_reuse_from<-last_profile$pilot_C
      profiles[[pi]]<-pr;last_profile<-pr;profile_reuses<-profile_reuses+1L;next
    }
    scales<-lapply(pilots,function(pp)if(inherits(pp,'error'))pp else tryCatch(
      vapply(hgrid,function(h).covariance_pilot_huber(pp$radial_values,h)$scale,0),error=function(e)e))
    dgrid<-sort(unique(as.numeric(cfg$cv$C_grid)));initial_dgrid<-dgrid
    if(any(!is.finite(dgrid)|dgrid<=0))stop('Invalid reconstruction grid')
    tested<-numeric();records<-list();expanded<-0L;refined<-FALSE;added<-numeric();coarse<-NULL
    previous<-vector('list',length(splits))
    repeat {
      fresh<-setdiff(dgrid,tested)
      for(D in fresh)for(i in seq_along(splits)) {
        pp<-pilots[[i]];ss<-scales[[i]];error<-''
        st<-if(inherits(pp,'error'))pp else if(inherits(ss,'error'))ss else tryCatch({
          R<-soft_residual(pp$residual,D,threshold_rate(method,pp$n_effective,d),
            cfg$numerics$eig_floor,require_pd=FALSE)
          old<-previous[[i]]
          if(!is.null(old)&&identical(R,old$residual)) {
            shape_score_reuses<-shape_score_reuses+1L;old$stats
          } else {
            z<-.covariance_pilot_shape_stats(pp,D,cfg,validation_cov[[i]])
            previous[[i]]<-list(residual=R,stats=z);z
          }
        },error=function(e)e)
        scores<-rep(Inf,length(hgrid));S2<-SV<-traceS<-NA_real_;shape_hash<-''
        if(inherits(st,'error'))error<-conditionMessage(st) else {
          S2<-st$sum_S_squared;SV<-st$tr_S_validation;traceS<-st$shape_trace;shape_hash<-st$shape_hash
          scores<-(ss^2*S2-2*ss*SV)/d
          if(any(!is.finite(scores))) {scores[]<-Inf;error<-'Nonfinite covariance-Frobenius validation score'}
        }
        scales_out<-if(inherits(ss,'error'))rep(NA_real_,length(hgrid))else ss
        records[[length(records)+1L]]<-data.frame(pilot_C=Cp,reconstruction_C=D,huber_c=hgrid,
          split_id=i,repeat_id=splits[[i]]$repeat_id,fold=splits[[i]]$fold,
          n_train=nrow(train[[i]]),n_validation=nrow(validation[[i]]),
          H=hgrid*nrow(train[[i]])^(2/2.1),training_scale=scales_out,
          sum_S_squared=S2,tr_S_validation=SV,shape_trace=traceS,score=scores,error=error,
          training_hash=fold_hashes$training_hash[i],validation_hash=fold_hashes$validation_hash[i],
          validation_covariance_hash=fold_hashes$validation_covariance_hash[i],
          center_hash=if(inherits(pp,'error'))''else .covariance_pilot_hash(pp$center),shape_hash=shape_hash)
      }
      tested<-union(tested,fresh);detail<-do.call(rbind,records)
      groups<-split(seq_len(nrow(detail)),paste(format(detail$reconstruction_C,digits=17),
        format(detail$huber_c,digits=17),sep='|'))
      summary<-do.call(rbind,lapply(groups,function(ix){z<-detail[ix,,drop=FALSE]
        if(nrow(z)!=length(splits)||anyDuplicated(z$split_id))stop('Incomplete/duplicated joint candidate fold tuple')
        data.frame(pilot_C=Cp,reconstruction_C=z$reconstruction_C[1L],huber_c=z$huber_c[1L],
          score=if(any(!is.finite(z$score)))Inf else weighted.mean(z$score,z$n_validation),
          valid_folds=sum(is.finite(z$score)),total_folds=nrow(z))
      }))
      summary<-summary[order(summary$score,summary$reconstruction_C,summary$huber_c),,drop=FALSE]
      if(!any(is.finite(summary$score))) {
        if(any(vapply(pilots,inherits,TRUE,'error'))||any(vapply(scales,inherits,TRUE,'error'))||expanded>=cfg$cv$max_expand)break
        dgrid<-sort(unique(c(dgrid,max(dgrid)*c(2,4))));expanded<-expanded+1L;next
      }
      bestD<-summary$reconstruction_C[1L]
      if(refined)break
      low<-bestD==min(dgrid);high<-bestD==max(dgrid)
      if((!low&&!high)||expanded>=cfg$cv$max_expand) {
        coarse<-summary;added<-.cv_local_midpoints(dgrid,bestD);refined<-TRUE
        if(!length(added))break
        dgrid<-sort(unique(c(dgrid,added)));next
      }
      dgrid<-sort(unique(c(dgrid,if(low)min(dgrid)*c(.25,.5)else max(dgrid)*c(2,4))))
      expanded<-expanded+1L
    }
    fold_radial<-lapply(pilots,function(pp)if(inherits(pp,'error'))NULL else pp$radial_values)
    fold_centers<-lapply(pilots,function(pp)if(inherits(pp,'error'))NULL else pp$center)
    fold_diagnostics<-lapply(pilots,function(pp)if(inherits(pp,'error'))list(error=conditionMessage(pp))else pp$diagnostics)
    pr<-list(pilot_C=Cp,details=detail,summary=summary,initial_grid=initial_dgrid,grid=dgrid,
      expansions=expanded,added_midpoints=added,coarse_summary=coarse,
      pilot_failed_folds=which(vapply(pilots,inherits,TRUE,'error')),
      fold_radial=fold_radial,fold_centers=fold_centers,fold_diagnostics=fold_diagnostics)
    profiles[[pi]]<-pr;last_profile<-pr
  }
  joint<-do.call(rbind,lapply(profiles,function(pr)pr$summary))
  joint<-joint[order(joint$score,ifelse(is.na(joint$pilot_C),0,joint$pilot_C),
    joint$reconstruction_C,joint$huber_c),,drop=FALSE];rownames(joint)<-NULL
  if(!any(is.finite(joint$score))) {
    errors<-unique(unlist(lapply(profiles,function(pr)pr$details$error)))
    errors<-errors[nzchar(errors)]
    stop('All covariance-Frobenius joint candidates failed: ',paste(errors,collapse='; '))
  }
  raw_full<-ss_raw(X,m,cfg)
  cache<-list();attempts<-list();selected<-NULL
  for(rank in which(is.finite(joint$score))) {
    cand<-joint[rank,];Cp<-cand$pilot_C;D<-cand$reconstruction_C;h<-cand$huber_c
    ck<-format(Cp,digits=17)
    if(is.null(cache[[ck]])) {
      got<-tryCatch({
          base<-fit_from_pilot(raw_full,Cp,'scatter',cfg,need_precision=FALSE)
          list(base=base,pilot=.covariance_pilot_tyler(X,raw_full,base,Cp,m,cfg))
      },error=function(e)e);cache[[ck]]<-got
    }
    got<-cache[[ck]]
    candidate_fit<-if(inherits(got,'error'))got else tryCatch({
      f<-fit_from_pilot(got$pilot,D,'scatter',cfg,need_precision=FALSE)
      s<-.covariance_pilot_huber(got$pilot$radial_values,h)
      # The outer Tyler step consumes an explicitly checked SS inverse.
      # Keep this feasibility check after scoring, in the same CV rank order.
      if(is.null(got$base$precision)) {
        got$base<-fit_from_pilot(raw_full,Cp,'hybrid_scatter',cfg)
        cache[[ck]]<-got
      }
      list(fit=f,scale=s,base=got$base,pilot=got$pilot)
    },error=function(e)e)
    ok<-!inherits(candidate_fit,'error')
    attempts[[length(attempts)+1L]]<-data.frame(pilot_C=Cp,reconstruction_C=D,huber_c=h,
      cv_rank=rank,success=ok,error=if(ok)''else conditionMessage(candidate_fit))
    if(ok){selected<-candidate_fit;selected$rank<-rank;selected$Cp<-Cp;selected$D<-D;selected$h<-h;break}
  }
  if(is.null(selected))stop('No CV-ranked covariance-Frobenius full refit is feasible')
  details<-do.call(rbind,lapply(profiles,function(pr)pr$details))
  elapsed<-unname(proc.time()[3L]-started)
  cv<-list(loss='unbiased-validation-covariance ordinary Frobenius risk proxy',
    formula='(s^2 * sum(S*S) - 2*s*sum(S*V))/d; V centered within validation, denominator Nv-1',
    selection_rule='joint Cp,D,h; every fold finite; ties smaller Cp then D then h; full-refit feasibility in CV rank order',
    details=details,summary=joint,splits=splits,fold_hashes=fold_hashes,fold_global_rows=fold_rows,
    input_hash=input_hash,global_rows=global_rows,global_row_scope='input_local',seed=seed,
    pilot_initial_grid=pgrid,pilot_grid=pgrid,pilot_expansions=0L,huber_grid=hgrid,
    profiles=profiles,selected_C=selected$Cp,selected_reconstruction_C=selected$D,
    selected_huber_c=selected$h,selected_score=joint$score[selected$rank],
    full_refit_attempts=do.call(rbind,attempts),Tyler_pilots_built=pilots_built,
    identical_pilot_reuses=pilot_reuses,identical_profile_reuses=profile_reuses,
    identical_reconstruction_score_reuses=shape_score_reuses,elapsed_seconds=elapsed)
  list(C=selected$Cp,fit=selected$base,cv=cv,tyler_pilot=selected$pilot)
}
