function selftest()
% Verify the regression on synthetic observations, and validate the public Figure 5 inputs.
% No imaging, participant records, or Statistics and Machine Learning Toolbox required.
n=39; i=(1:n)'; mb=i>17;
group=repmat("ALL",n,1);group(mb)="MB";
baseline_pp=50+11*sin(.57*i); gain_pp=8*sin(.43*i)+5*cos(.17*i);
age=12+2*cos(.32*i);sex=repmat("F",n,1);sex(mod(i,2)==0)="M";
mean_fd=.2+.07*sin(.81*i);change_fd=.04*cos(.61*i);
C=table(group,baseline_pp,gain_pp,age,sex,mean_fd,change_fd);
x=[17*cos(.23*i),15*sin(.31*i),8*sin(.87*i)+6*cos(.46*i)];
res=ppi_followup.gain_statistics(x,C);
primary=res(res.model=="primary_pooled_within_group",:);
assert(height(res)==12 && height(primary)==3 && all(primary.df==31));
for j=1:3
    K=[baseline_pp,age,double(sex=="M"),mean_fd,change_fd,x(:,j)/10];
    K(mb,:)=K(mb,:)-mean(K(mb,:),1);K(~mb,:)=K(~mb,:)-mean(K(~mb,:),1);
    X=[ones(n,1),double(mb),K]; b=X\gain_pp;
    A=(X'*X)\X';e=gain_pp-X*b;h=diag(X*A);
    covariance=A*diag((e./(1-h)).^2)*A';
    loo=zeros(n,1);
    for k=1:n
        keep=i~=k;without=X(keep,:)\gain_pp(keep);loo(k)=without(end);
    end
    r=primary(j,:);
    assert(abs(r.slope_pp_per_10_units-b(end))<1e-8 && abs(r.se_hc3-sqrt(covariance(end,end)))<1e-8);
    assert(abs(r.loo_slope_min-min(loo))<1e-8 && abs(r.loo_slope_max-max(loo))<1e-8);
end
[ps,ord]=sort(primary.p_two_sided_hc3);
assert(max(abs(primary.p_holm_three(ord)-min(1,cummax(ps.*[3;2;1]))))<1e-12);
pkg=fileparts(mfilename('fullpath'));ref=fullfile(pkg,'reference_tables');
a=fullfile(ref,'Olesen_MB34_recall_PPI_components.tsv');
b=fullfile(ref,'Olesen_MB34_WM5_coupling_gain.tsv');
assert(strcmpi(olesen.sha256(a),'29677f4aba6a157409f8f7a24f70995a0f71f1d2ec23627ff3bba756d151c201'));
assert(strcmpi(olesen.sha256(b),'2949794805cf30b400542b3ab5ec298c800db61aa4edeea8d5b1169bd8c69623'));
parts=olesen.readTsv(a);historical=olesen.readTsv(b);
assert(height(parts)==36 && height(historical)==12);
f=historical(string(historical.model)=="primary_pooled_within_group",:);
assert(all(abs(asNumber(f.slope_pp_per_10_units)-[.45;-.13;-.99])<=.005) && all(asNumber(f.p_holm_three)==1));
fprintf('PPI follow-up self-test passed.\n');
end
