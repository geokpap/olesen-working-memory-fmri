function report=validate_translation()
% Run native, deterministic checks against the archived model on synthetic counts.
% The synthetic arrays carry no study data. Add the package parent to the path.
N=8; g=repelem([0;1],4); t=repmat([0;1],N,1); id=repelem((1:N)',2);
gg=repelem(g,2); X=[ones(2*N,1),gg,t,gg.*t];
Y=[1 1;2 3;3 2;4 5;1 2;2 4;4 5;5 6]; y=reshape(Y',[],1); n=6*ones(size(y));
theta=[-.35;.27;.31;.80;log(1.1)]; m=behavior_models.paired_likelihood.model(X,y,n,id,80);
[v,gradient,H]=behavior_models.paired_likelihood.evaluate(m,theta);
assert(abs(v-25.023641672373163)<1e-8);
assert(max(abs(gradient-[.04074543;-.20790742;.28659138;-.11320666;.99724583]))<1e-7);
assert(max(abs(diag(H)-[4.83810171;2.36983436;5.73351073;2.60591032;6.47958460]))<1e-7);
for j=1:5
    step=zeros(5,1); step(j)=1e-5;
    [~,a]=behavior_models.paired_likelihood.evaluate(m,theta+step);
    [~,b]=behavior_models.paired_likelihood.evaluate(m,theta-step);
    assert(max(abs((a-b)/(2e-5)-H(:,j)))<1e-7);
end
fit=behavior_models.paired_likelihood.fit(m);
assert(abs(fit.loglik+24.90732729434954)<1e-7);
assert(max(abs(fit.theta-[-.38674815;.38795653;.19588753;.88542998;-.06575145]))<5e-5);
assert(max(abs(fit.se-[.64782087;.92019551;.62653726;.92487677;.40989505]))<5e-5);
assert(max(abs(behavior_models.paired_likelihood.holm([.04 .01 .91 .03])-[.09 .04 .91 .09]))<1e-12);
pair=behavior_models.paired_interval_stats([1;2;3],[3;1;4],6, ...
    [1 2 3; 1 1 1; 2 2 2; 3 3 3],'synthetic','WM5');
assert(abs(pair.p-.75)<1e-12 && abs(pair.mean_change_pp-100/9)<1e-12 && ...
    pair.improved==2 && pair.lower==1);
for q=[80 120 160 161 201]
    [z,lw]=behavior_models.paired_likelihood.quadrature(q); weights=exp(lw);
    assert(max(abs([sum(weights)-1,sum(weights.*z),sum(weights.*z.^2)-1,sum(weights.*z.^4)-3]))<1e-10);
end
ii=repelem((0:7)',3); jj=repmat((0:2)',8,1); tp=mod(ii+2*jj,5)+1; y=mod(3*ii+jj+2,7); n=6*ones(size(ii));
theta=[-.2;.1;.3;.25;-.05;log(.7)];
a=behavior_models.timepoint_likelihood.model(ii+1,tp,y,n,'binomial',201,false);
[v,g]=behavior_models.timepoint_likelihood.evaluate(a,theta);
assert(abs(v-51.069387177822534)<1e-8 && ...
    max(abs(g-[4.42292082;-5.71689427;2.01314227;1.03682330;-.98796791;-.22259944]))<1e-7);
a=behavior_models.timepoint_likelihood.model(ii+1,tp,y,n,'betabinomial',201,false);
th=[theta;log(7)]; [v,g]=behavior_models.timepoint_likelihood.evaluate(a,th);
assert(abs(v-47.06931509913347)<1e-8 && ...
    max(abs(g-[2.46355131;-3.1760779;.99955594;.62369318;-.28243539;.73615434;1.47780441]))<1e-7);
check=behavior_models.timepoint_likelihood.validate_quadrature(a,th);
y=behavior_models.timepoint_likelihood.inverse_binomial(6*ones(4,1),[.25;.75;.25;.75],[0;0;.90;.90]);
assert(isequal(y,[0;6;3;3]));
report=struct('status','passed','paired_log_likelihood',fit.loglik,'longitudinal_beta_binomial_negative_log_likelihood',v,...
    'longitudinal_beta_binomial_adaptive_check',check);
end
