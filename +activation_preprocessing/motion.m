function value=motion(action,varargin)
switch action
    case 'numeric_table'
        value=activation_preprocessing.support('numeric',varargin{1});
        assert(size(value,1)==varargin{2} && (numel(varargin)<3 || size(value,2)==varargin{3}),'Wrong motion table shape');
    case 'motion_columns'
        prior=varargin{1}; X=activation_preprocessing.firstlevel_confounds('friston24',varargin{2},varargin{3});
        match=@(a,b)activation_preprocessing.firstlevel_confounds('matches',a,b);
        n=size(prior,2);
        if ismember(n,[6 12 24]) && match(prior,X(:,1:n)), value=1:n; return; end
        value=zeros(1,n);
        for j=1:n
            which=find(arrayfun(@(i)match(prior(:,j),X(:,i)),1:size(X,2)));
            assert(isscalar(which) && ~ismember(which,value),'Ambiguous or repeated historical nuisance column');
            value(j)=which;
        end
    otherwise, error('Unknown motion operation %s',action);
end
end
