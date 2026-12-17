function x=adjustedDesign(allIndicator,age,sexIndicator,meanFD,deltaFD)
x=[ones(numel(allIndicator),1),double(allIndicator(:)),double(age(:)),...
   double(sexIndicator(:)),double(meanFD(:)),double(deltaFD(:))];
assert(all(ismember(x(:,2),[0 1])) && all(ismember(x(:,4),[0 1])),'Invalid indicators');
x(:,3:end)=x(:,3:end)-mean(x(:,3:end),1);
assert(size(x,1)>6 && all(isfinite(x(:))) && rank(x)==6,'Adjusted design needs full rank');
end
