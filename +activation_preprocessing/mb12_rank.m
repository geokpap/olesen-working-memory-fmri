function varargout = mb12_rank(operation,varargin)
% Rank, column-span and estimability checks for the corrected motion design.
switch char(operation)
    case 'unit_columns', varargout={unitColumns(varargin{1})};
    case 'reduce_nuisance_basis', [varargout{1:nargout}]=reduce(varargin{1});
    case 'verify_design_equivalence', varargout={verify(varargin{:})};
    otherwise, error('Unknown rank check %s',operation);
end
end
function U=unitColumns(X)
assert(ismatrix(X) && all(size(X)>0) && all(isfinite(X(:))),'Invalid design matrix.');
X=double(X); p=max(abs(X),[],1); ix=p>0; U=zeros(size(X));
sub=X(:,ix)./p(ix); U(:,ix)=sub./vecnorm(sub);
end
function err=projection(X,Q)
err=max(vecnorm(X-Q*(Q'*X)));
end
function tol=tolerance(X)
tol=16*eps*max(size(X));
end
function [r,err]=contrastCheck(X,C)
U=unitColumns(X); peaks=max(abs(X),[],1); ix=peaks>0;
assert(~any(any(C(:,~ix))),'Contrast uses a zero design column.');
scaled=zeros(size(C)); scaled(:,ix)=C(:,ix)./peaks(ix)./vecnorm(X(:,ix)./peaks(ix));
[~,S,V]=svd(U,'econ'); s=diag(S); r=sum(s>tolerance(U)*s(1));
err=projection(unitColumns(scaled.'),V(:,1:r));
assert(err<=1e-6,'Unestimable task contrast.');
end
function [kept,proof]=reduce(X)
U=unitColumns(X); s=svd(U,'econ'); tol=tolerance(U);
r=sum(s>tol*s(1)); width=size(U,2);
assert(r>0,'All corrected nuisance terms are zero.');
if r==width
    kept=1:width;
else
    residual=U; kept=zeros(1,r);
    for i=1:r
        normColumn=vecnorm(residual); normColumn(kept(1:i-1))=-1;
        [~,kept(i)]=max(normColumn);
        [Q,~]=qr(U(:,kept(1:i)),0); residual=U-Q*(Q'*U);
    end
    kept=sort(kept);
end
[Q,S,~]=svd(U(:,kept),'econ'); sk=diag(S); err=projection(U,Q);
assert(sk(end)>tol*sk(1) && err<=tol,'Unstable nuisance column selection.');
proof=struct('original_columns',width,'rank',r,'kept_columns_1_based',kept, ...
    'dropped_columns_1_based',setdiff(1:width,kept),'normalized_singular_values',s, ...
    'normalized_selected_condition',sk(1)/sk(end),'maximum_relative_column_residual',err, ...
    'relative_tolerance',tol);
end
function proof=verify(X,C,R,D,k)
assert(all(cellfun(@(v) ismatrix(v)&&all(isfinite(v(:))),{X,C,R,D})), ...
    'Invalid full or reduced design.');
assert(size(X,1)==size(R,1) && size(X,2)>=size(R,2) && size(R,2)>k && k>0 ...
    && size(C,2)==size(X,2) && size(D,2)==size(R,2) && size(C,1)==size(D,1) && size(C,1)>0);
assert(isequal(X(:,1:k),R(:,1:k)) && isequal(C(:,1:k),D(:,1:k)) && ...
    ~any(any(C(:,k+1:end))) && ~any(any(D(:,k+1:end))),'Task columns or contrast changed.');
[fr,fe]=contrastCheck(X,C);
F=unitColumns(X(:,k+1:end)); N=unitColumns(R(:,k+1:end)); [Q,S,~]=svd(N,'econ');
s=diag(S); assert(s(end)>tolerance(N)*s(1) && all(any(N,1)),'Rank deficient nuisance design.');
forward=projection(F,Q); [U,S,~]=svd(F,'econ'); fs=diag(S); nr=size(N,2);
assert(nr<=numel(fs) && fs(nr)>tolerance(F)*fs(1),'New nuisance direction.');
backward=projection(N,U(:,1:nr));
assert(max(forward,backward)<=2e-6 && rank(R)==size(R,2),'Reduced FEAT span differs.');
[rr,re]=contrastCheck(R,D); assert(rr==size(R,2),'Reduced normalized design is rank deficient.');
proof=struct('task_columns',k,'original_columns',size(X,2),'corrected_columns',size(R,2), ...
    'task_and_contrast_weights_exact',true,'full_normalized_rank',fr,'fitted_normalized_rank',rr, ...
    'full_normalized_contrast_residual',fe,'fitted_normalized_contrast_residual',re, ...
    'maximum_full_to_reduced_relative_residual',forward,'maximum_reduced_to_full_relative_residual',backward, ...
    'vest_precision_tolerance',2e-6);
end
