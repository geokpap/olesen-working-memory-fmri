function b=bootMeans(values,draws)
% Shared within-participant row draws for every endpoint.
b=zeros(size(draws,1),size(values,2));
for k=1:size(values,2), v=values(:,k); b(:,k)=mean(v(draws),2); end
end
