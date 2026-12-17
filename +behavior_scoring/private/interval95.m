function limits=interval95(b)
% Type-7 linear 2.5th and 97.5th percentiles.
ordered=sort(b,1); rank=1+(size(b,1)-1)*[.025;.975]; i=floor(rank);
limits=ordered(i,:)+(rank-i).*(ordered(ceil(rank),:)-ordered(i,:));
end
