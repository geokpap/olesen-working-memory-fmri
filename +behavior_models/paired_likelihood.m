classdef paired_likelihood
% Marginal binomial logistic model with a normally distributed child intercept.
methods (Static)
    function a=holm(p)
        original=size(p); p=p(:); [s,o]=sort(p); a=zeros(size(p));
        a(o)=min(1,cummax((numel(s):-1:1)'.*s)); a=reshape(a,original);
    end
    function [z,lw]=quadrature(q)
        % Jacobi eigenvalues give normal nodes; recurrence avoids loss of tail weights.
        persistent cache
        if isempty(cache), cache=cell(0,2); end
        if q<=size(cache,1) && ~isempty(cache{q,1}), z=cache{q,1}; lw=cache{q,2}; return; end
        d=sqrt(1:q-1); z=sort(eig(diag(d,1)+diag(d,-1)))';
        p0=zeros(size(z)); p1=ones(size(z));
        for k=1:q-1
            p2=(z.*p1-sqrt(k-1)*p0)/sqrt(k); p0=p1; p1=p2;
        end
        lw=-log(q)-2*log(abs(p1)); cache{q,1}=z; cache{q,2}=lw;
    end
    function r=opt(fun,x,lb,ub,maxit)
        % Bounded ML with analytic gradients, SciPy's original parameter bounds.
        if exist('OCTAVE_VERSION','builtin') && exist('sqp','file')
            df=@(v)behavior_models.paired_likelihood.gradient(fun,v);
            [a,b,info]=sqp(x(:),{fun,df},[],[],lb(:),ub(:),maxit,1e-9);
            ok=info==101 || info==104;
        else
            opts=optimoptions('fmincon','Display','off','Algorithm','sqp',...
                'SpecifyObjectiveGradient',true,'MaxIterations',maxit,'OptimalityTolerance',1e-8,...
                'StepTolerance',1e-12,'ConstraintTolerance',1e-10,'MaxFunctionEvaluations',30000);
            [a,b,info]=fmincon(fun,x(:),[],[],[],[],lb(:),ub(:),[],opts); ok=info>0;
        end
        [~,g]=fun(a); r=struct('theta',a,'value',b,'success',ok,'gradient',g,'exitflag',info);
    end
    function g=gradient(fun,x)
        [~,g]=fun(x);
    end
    function m=model(X,y,n,id,q)
        X=double(X); y=double(y(:)); n=double(n(:)); id=double(id(:));
        assert(size(X,1)==numel(y) && numel(y)==numel(n) && numel(n)==numel(id) && all(y>=0 & y<=n),'Bad count shape');
        assert(rank(X)==size(X,2),'Rank deficient design');
        [nodes,weights]=behavior_models.paired_likelihood.quadrature(q);
        group=sparse(id,1:numel(id),1,max(id),numel(id));
        m=struct('X',X,'y',y(:),'n',n(:),'id',id(:),'S',group,'nodes',nodes,'lw',weights,...
            'C',gammaln(n(:)+1)-gammaln(y(:)+1)-gammaln(n(:)-y(:)+1));
    end
    function [f,g,H,person]=evaluate(m,t)
        p=size(m.X,2); z=exp(t(end))*m.nodes;
        eta=m.X*t(1:p)+z; prob=1./(1+exp(-eta)); res=m.y-m.n.*prob;
        ll=m.S*(m.C+m.y.*eta-m.n.*(max(eta,0)+log1p(exp(-abs(eta)))))+m.lw;
        shift=max(ll,[],2); person=shift+log(sum(exp(ll-shift),2)); f=-sum(person);
        if nargout<2, return; end
        w=exp(ll-person); wo=w(m.id,:);
        g=-[m.X'*sum(wo.*res,2);sum(sum(wo.*res.*z))];
        if nargout<3, return; end
        v=m.n.*prob.*(1-prob); score=zeros(size(w,1),p+1);
        % Negative conditional Hessian averaged over each participant's posterior.
        H=zeros(p+1); H(1:p,1:p)=m.X'*(m.X.*sum(wo.*v,2));
        H(1:p,end)=m.X'*sum(wo.*v.*z,2); H(end,1:p)=H(1:p,end)';
        H(end,end)=sum(sum(wo.*(v.*z.^2-res.*z)));
        % Louis identity: subtract posterior variance of the complete-data score.
        for k=1:numel(z)
            u=[m.S*(m.X.*res(:,k)),m.S*(res(:,k)*z(k))];
            H=H-u'*(u.*w(:,k)); score=score+u.*w(:,k);
        end
        H=H+score'*score; H=(H+H')/2;
    end
    function r=fit(m,start)
        p=size(m.X,2);
        if nargin<2 || isempty(start)
            z=behavior_models.paired_likelihood.opt(@(b)behavior_models.paired_likelihood.pooled(m,b),zeros(p,1),-20*ones(p,1),20*ones(p,1),400);
            b=z.theta;
        else
            b=start(1:p);
        end
        sig=[.35 1 2]; fits=cell(3,1); vals=zeros(3,1);
        for k=1:3
            fits{k}=behavior_models.paired_likelihood.opt(@(t)behavior_models.paired_likelihood.evaluate(m,t),...
                [b;log(sig(k))],[-20*ones(p,1);-9],[20*ones(p,1);3],1500);
            vals(k)=fits{k}.value;
        end
        [~,i]=min(vals); r=fits{i}; [~,g,H]=behavior_models.paired_likelihood.evaluate(m,r.theta);
        assert(min(eig(H))>1e-6,'Insufficient information at optimum');
        r.cov=H\eye(p+1); r.se=sqrt(diag(r.cov)); r.loglik=-r.value;
        r.grad=max(abs(g)); r.sigma=exp(r.theta(end)); r.spread=max(vals)-min(vals);
    end
    function [f,g]=pooled(m,b)
        eta=m.X*b; f=sum(m.n.*(max(eta,0)+log1p(exp(-abs(eta))))-m.y.*eta);
        g=m.X'*(m.n./(1+exp(-eta))-m.y);
    end
    function m=dataset(people,condition,kind,q)
        % Stack earlier rows, then later rows; id joins the two for each child.
        N=height(people); g=double(people.group=="ALL"); tt=[zeros(N,1);ones(N,1)]; group=[g;g];
        X=[ones(2*N,1),group,tt,group.*tt]; cols={};
        if ismember(kind,["interval","age_sex_interval","age_sex_interval_motion"]), cols={'interval_days'}; end
        if ismember(kind,["age_sex_interval","age_sex_interval_motion"]), cols=[cols,{'age','sex'}]; end
        if strcmp(kind,'age_sex_interval_motion'), cols=[cols,{'mean_FD','FD_change'}]; end
        for j=1:numel(cols)
            if strcmp(cols{j},'sex'), v=double(people.sex=="M"); else, v=people.(cols{j}); end
            assert(all(isfinite(v)) && std(v,1)>0,'Invalid covariate'); v=(v-mean(v))/std(v,1);
            X=[X,[v;v],[zeros(N,1);v]]; %#ok<AGROW>
        end
        a=char(string(condition)+"_D1_"); b=char(string(condition)+"_D2_");
        m=behavior_models.paired_likelihood.model(X,[people.([a 'correct']); people.([b 'correct'])],...
            [people.([a 'n']);people.([b 'n'])],repmat((1:N)',2,1),q);
    end
    function m=load_dataset(people,full,q)
        N=height(people); g=double(people.group=="ALL"); X=[];y=[];n=[];
        for t=0:1
            for c=["Control","WM3","WM5"]
                u=ones(N,1); a=double(c=="WM3"); b=double(c=="WM5");
                row=[u,g,t*u,a*u,b*u,g*t,g*a,g*b,t*a*u,t*b*u];
                if full, row=[row,g*t*a,g*t*b]; end
                key=char(c+"_D"+string(t+1)+"_"); X=[X;row]; %#ok<AGROW>
                y=[y;people.([key 'correct'])]; n=[n;people.([key 'n'])]; %#ok<AGROW>
            end
        end
        m=behavior_models.paired_likelihood.model(X,y,n,repmat((1:N)',6,1),q);
    end
    function s=serial(r,i)
        if nargin<2, i=4; end
        b=r.theta(i); se=r.se(i); s=struct('beta_ALL_by_later_visit',b,'SE',se,'OR',exp(b),...
            'CI95_OR',exp(b+[-1 1]*1.95996398454*se),'p_Wald',erfc(abs(b/se)/sqrt(2)),...
            'sigma_random_intercept',r.sigma,'log_likelihood',r.loglik,'max_abs_gradient',r.grad,...
            'multistart_loglik_spread',r.spread);
    end
end
end
