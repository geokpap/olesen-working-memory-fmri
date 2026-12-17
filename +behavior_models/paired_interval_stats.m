function r=paired_interval_stats(a,b,expected,draws,interval,c)
% Summarize one complete, observed MB interval with shared integer bootstrap indices.
a=double(a(:)); b=double(b(:)); N=numel(a);
assert(N==numel(b) && size(draws,2)==N && all(a>=0 & a<=expected & b>=0 & b<=expected),'Invalid paired count arrays');
x=100*a/expected; y=100*b/expected; d=y-x;
ci=[ci_for(x,draws),ci_for(y,draws),ci_for(d,draws)];
r=struct('interval',interval,'condition',c,'n',N,'mean_before_pp',mean(x),'mean_after_pp',mean(y),...
    'mean_change_pp',mean(d),'before_ci_low_pp',ci(1,1),'before_ci_high_pp',ci(2,1),...
    'after_ci_low_pp',ci(1,2),'after_ci_high_pp',ci(2,2),'ci_low_pp',ci(1,3),'ci_high_pp',ci(2,3),...
    'improved',sum(d>0),'unchanged',sum(d==0),'lower',sum(d<0),'p',exact_signflip(b-a));
end

function ci=ci_for(v,draws)
ci=behavior_models.model_inputs.percentiles(mean(reshape(v(draws),size(draws)),2));
end

function p=exact_signflip(d)
lim=sum(abs(d)); mass=zeros(1,2*lim+1); mass(lim+1)=1;
for k=1:numel(d)
    s=abs(d(k));
    if s==0, continue; end
    next=zeros(size(mass)); next(1+s:end)=mass(1:end-s)/2;
    next(1:end-s)=next(1:end-s)+mass(1+s:end)/2; mass=next;
end
p=sum(mass(abs(-lim:lim)>=abs(sum(d))));
end
