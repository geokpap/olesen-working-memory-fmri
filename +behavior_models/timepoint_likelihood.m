classdef timepoint_likelihood
% Random-intercept binomial/beta-binomial ML for missing or unbalanced visits.
methods (Static)
    function m=model(id,tp,y,n,family,q,isnull)
        if nargin<7, isnull=false; end
        assert(ismember(family,{'binomial','betabinomial'}),'Unknown observation family');
        id=double(id(:));tp=double(tp(:));y=double(y(:));n=double(n(:));
        assert(isequal(size(id),size(tp),size(y),size(n)) && ~isempty(id) && ...
            all(y>=0 & y<=n & n>0) && all(ismember(tp,1:5)),'Invalid visit rows');
        [~,~,id]=unique(id); % Dense internal indexing for the shared child intercept.
        S=sparse(id,1:numel(id),1,max(id),numel(id)); k=5;
        obsTP=tp;
        if isnull, tp=ones(size(tp));k=1; end
        [z,lw]=behavior_models.paired_likelihood.quadrature(q);
        m=struct('id',id,'tp',tp,'originalTP',obsTP,'y',y,'n',n,'family',char(family),'k',k,'isnull',isnull,...
            'S',S,'z',z,'lw',lw,'C',gammaln(n+1)-gammaln(y+1)-gammaln(n-y+1));
    end
    function [f,g,per]=evaluate(m,theta)
        k=m.k; u=exp(theta(k+1))*m.z; eta=theta(m.tp)+u;
        pp=1./(1+exp(-eta)); unknown=m.n-m.y;
        ll=m.C+m.y.*eta-m.n.*(max(eta,0)+log1p(exp(-abs(eta)))); sc=m.y-m.n.*pp;
        useBeta=strcmp(m.family,'betabinomial');
        if useBeta
            phi=exp(theta(k+2)); a=max(1e-12,pp.*phi); b=max(1e-12,(1-pp).*phi);
            sp=zeros(size(eta));
            for j=1:max(m.n)-1
                yes=m.y>j; no=unknown>j; total=m.n>j;
                ll=ll+yes.*log1p(j./a)+no.*log1p(j./b)-total.*log1p(j/phi);
                sc=sc-yes.*(j./(a+j)).*(1-pp)+no.*(j./(b+j)).*pp;
                sp=sp-yes.*j./(a+j)-no.*j./(b+j)+total.*(j/(phi+j));
            end
        end
        joint=m.S*ll+m.lw; shift=max(joint,[],2);
        per=shift+log(sum(exp(joint-shift),2)); f=-sum(per);
        if nargout<2, return; end
        post=exp(joint-per); W=post(m.id,:); contrib=sum(W.*sc,2);
        g=zeros(k+1+useBeta,1);
        for j=1:k, g(j)=-sum(contrib(m.tp==j)); end
        g(k+1)=-sum(sum(W.*sc.*u));
        if useBeta, g(k+2)=-sum(sum(W.*sp)); end
    end
    function r=fit(m,start,multiple)
        if nargin<2, start=[]; end
        if nargin<3, multiple=true; end
        k=m.k; frac=accumarray(m.tp,m.y,[k 1])./accumarray(m.tp,m.n,[k 1]);
        frac=max(.02,min(.98,frac)); base=[log(frac./(1-frac));0];
        lb=[-12*ones(k,1);-6]; ub=[12*ones(k,1);2.3];
        if strcmp(m.family,'betabinomial'), base(end+1)=log(8); lb(end+1)=-4; ub(end+1)=10; end
        if isempty(start), starts=base; else, starts=start(:); end
        if multiple
            extra=repmat(base,1,2); extra(k+1,:)=log([.4 1.5]); starts=[starts,extra];
        end
        best=Inf; r=[];
        for j=1:size(starts,2)
            trial=behavior_models.paired_likelihood.opt(@(t)behavior_models.timepoint_likelihood.evaluate(m,t),...
                starts(:,j),lb,ub,400);
            if isfinite(trial.value) && trial.value<best, best=trial.value; r=trial; end
        end
        assert(~isempty(r),'No finite optimum');
    end
    function v=marginal(m,t)
        eta=t(1:m.k)+exp(t(m.k+1))*m.z; v=(1./(1+exp(-eta)))*exp(m.lw(:));
    end
    function [covariance,ev]=covariance(m,t)
        h=1e-4; H=zeros(numel(t));
        for j=1:numel(t)
            d=zeros(size(t)); d(j)=h;
            [~,a]=behavior_models.timepoint_likelihood.evaluate(m,t+d);
            [~,b]=behavior_models.timepoint_likelihood.evaluate(m,t-d); H(:,j)=(a-b)/(2*h);
        end
        H=(H+H')/2; ev=eig(H); assert(min(ev)>0,'Nonpositive observed information'); covariance=H\eye(numel(t));
    end
    function check=validate_quadrature(m,t)
        [~,g,per]=behavior_models.timepoint_likelihood.evaluate(m,t);
        ns=numel(per); differences=[]; h=1e-4; gn=zeros(size(t));
        for i=unique([1 floor(ns/2)+1 ns])
            take=m.id==i; y=m.y(take); n=m.n(take); tp=m.tp(take); C=m.C(take);
            fun=@(z)behavior_models.timepoint_likelihood.log_density(z,t,m,tp,y,n,C);
            shift=max(fun(linspace(-6,6,121)));
            val=integral(@(z)exp(fun(z)-shift),-12,12,'AbsTol',1e-10,'RelTol',1e-10);
            differences(end+1)=abs(log(val)+shift-per(i)); %#ok<AGROW>
        end
        for j=1:numel(t)
            d=zeros(size(t));d(j)=h;
            gn(j)=(behavior_models.timepoint_likelihood.evaluate(m,t+d)-behavior_models.timepoint_likelihood.evaluate(m,t-d))/(2*h);
        end
        check=struct('max_independent_loglik_difference',max(differences),'max_gradient_difference',max(abs(gn-g)));
        assert(check.max_independent_loglik_difference<=1e-5 && check.max_gradient_difference<=.001,'Independent likelihood/score verification failed');
    end
    function a=log_density(z,t,m,tp,y,n,C)
        shape=size(z); x=reshape(z,1,[]); eta=t(tp)+exp(t(m.k+1))*x;
        if strcmp(m.family,'binomial')
            s=C+y.*eta-n.*(max(eta,0)+log1p(exp(-abs(eta))));
        else
            phi=exp(t(m.k+2)); a0=max(realmin,phi./(1+exp(-eta))); b0=max(realmin,phi./(1+exp(eta)));
            s=C+betaln(y+a0,n-y+b0)-betaln(a0,b0);
        end
        a=reshape(sum(s,1)-.5*x.^2-.5*log(2*pi),shape);
    end
    function s=summary_fit(m,fit)
        beta=strcmp(m.family,'betabinomial'); t=fit.theta;
        boundary=beta && t(7)>9.5; V=[]; ev=[]; ct={};
        prob=behavior_models.timepoint_likelihood.marginal(m,t);
        if ~boundary
            [V,ev]=behavior_models.timepoint_likelihood.covariance(m,t);
            for i=1:4
                delta=t(i+1)-t(i); se=sqrt(V(i+1,i+1)+V(i,i)-2*V(i+1,i));
                ct{i}=struct('comparison',sprintf('TP%d-TP%d',i+1,i),'change_pp',100*(prob(i+1)-prob(i)),...
                    'conditional_log_odds_difference',delta,'SE_log_odds',se,'Wald_p',erfc(abs(delta/se)/sqrt(2)));
            end
            h=behavior_models.paired_likelihood.holm(cellfun(@(r)r.Wald_p,ct));
            for j=1:numel(ct), ct{j}.Holm_p=h(j); end
        end
        null=behavior_models.timepoint_likelihood.model(m.id,m.originalTP,m.y,m.n,m.family,201,true);
        nf=behavior_models.timepoint_likelihood.fit(null); lr=max(0,2*(nf.value-fit.value));
        s=struct('family',m.family,'log_likelihood',-fit.value,'AIC',2*numel(t)+2*fit.value,'theta',t,...
            'random_intercept_sd',exp(t(6)),'beta_binomial_phi',[],'beta_binomial_rho',[],...
            'marginal_accuracy_pp',100*prob,'adjacent_contrasts',{ct},'omnibus_LR',lr,'omnibus_df',4,...
            'omnibus_asymptotic_p',gammainc(lr/2,2,'upper'),'null_theta',nf.theta,'converged',fit.success,...
            'max_abs_gradient',max(abs(fit.gradient)),'dispersion_boundary','','Hessian_eigenvalues',ev,...
            'covariance',V,'validation',behavior_models.timepoint_likelihood.validate_quadrature(m,t));
        if beta, s.beta_binomial_phi=exp(t(7)); s.beta_binomial_rho=1/(1+s.beta_binomial_phi); end
        if boundary, s.dispersion_boundary='BINOMIAL_LIMIT_NO_EXTRA_DISPERSION'; end
    end
    function y=inverse_binomial(n,prob,uniform)
        assert(all(n==6) && all(uniform>=0 & uniform<1),'Fixed stream is for six-trial visits');
        p=min(prob,1-prob); q=1-p; mass=exp(n.*log(q)); y=zeros(size(n));
        moving=uniform>mass & y<n;
        while any(moving)
            uniform(moving)=uniform(moving)-mass(moving);
            y(moving)=y(moving)+1;
            mass(moving)=mass(moving).*((n(moving)-y(moving)+1).*p(moving))./(y(moving).*q(moving));
            moving=uniform>mass & y<n;
        end
        flip=prob>.5; y(flip)=n(flip)-y(flip);
    end
    function row=boot_worker(mode,seed,full,selected,z,uniform)
        % Private stream for repeatability regardless of worker scheduling.
        if nargin<5, z=[]; uniform=[]; end
        isnull=strcmp(mode,'null');
        if isempty(z)
            stream=RandStream('mt19937ar','Seed',seed); z=randn(stream,size(full.S,1),1);
        end
        if isnull, src=selected.null_theta; k=1; tp=ones(size(full.originalTP)); else, src=selected.theta; k=5; tp=full.originalTP; end
        u=exp(src(k+1))*z;
        prob=1./(1+exp(-(src(tp)+u(full.id)))); y=zeros(size(full.n));
        if strcmp(full.family,'betabinomial')
            phi=exp(src(k+2)); prob=betaincinv(rand(stream,numel(prob),1),max(realmin,prob*phi),max(realmin,(1-prob)*phi));
        end
        if isempty(uniform)
            for j=1:numel(y), y(j)=sum(rand(stream,full.n(j),1)<prob(j)); end
        else
            % Invert the six-trial binomial using the archived uniform draw.
            % The original sampler used symmetry above .5 and the lower tail recurrence.
            y=behavior_models.timepoint_likelihood.inverse_binomial(full.n,prob,uniform);
        end
        m=behavior_models.timepoint_likelihood.model(full.id,full.originalTP,y,full.n,full.family,201,false);
        fit=behavior_models.timepoint_likelihood.fit(m,selected.theta,false);
        if ~fit.success || max(abs(fit.gradient))>.005, fit=behavior_models.timepoint_likelihood.fit(m,fit.theta,true); end
        row=struct('mode',mode,'seed',seed,'ok',false);
        if ~fit.success || max(abs(fit.gradient))>.02, row.message='Full bootstrap fit failed convergence checks'; return; end
        if isnull
            nu=behavior_models.timepoint_likelihood.model(full.id,full.originalTP,y,full.n,full.family,201,true);
            nf=behavior_models.timepoint_likelihood.fit(nu,selected.null_theta,false);
            if ~nf.success, nf=behavior_models.timepoint_likelihood.fit(nu,nf.theta,true); end
            row.ok=nf.success; row.LR=max(0,2*(nf.value-fit.value));
        else
            row.ok=true; row.marginal=100*behavior_models.timepoint_likelihood.marginal(m,fit.theta);
        end
    end
end
end
