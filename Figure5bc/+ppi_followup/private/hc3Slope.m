function [b,se,stat,df,pt,half,loo]=hc3Slope(X,y)
% Terminal OLS coefficient, HC3 SE, Student-t tails and exact deletion slopes.
[n,p]=size(X);
assert(n>p && rank(X)==p,'Slope cannot be estimated from this design.');
[Q,R]=qr(X,0);beta=R\(Q'*y);h=sum(Q.^2,2);
assert(all(1-h>1e-10),'Unit leverage prevents HC3 inference.');
A=R\Q';influence=A(end,:)'.*(y-X*beta)./(1-h);se=norm(influence);
assert(isfinite(se) && se>realmin,'Slope has no estimable robust SE.');
b=beta(end);df=n-p;stat=b/se;
pt=betainc(df/(df+stat^2),df/2,.5);
z=betaincinv(.05,df/2,.5);half=sqrt(df*(1/z-1))*se;
loo=b-influence;
end
