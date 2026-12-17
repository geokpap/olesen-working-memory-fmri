function out = firstlevel_confounds(operation,a,b)
% Rebuild the original X, dX, X.^2, dX.^2 set and check six-decimal archives.
switch char(operation)
    case 'friston24'
        assert(ismatrix(a) && size(a,2)==6 && size(a,1)>0,'Expected six MCFLIRT columns.');
        a=double(a); d=[zeros(1,6); diff(a,1,1)];
        out=[a d a.^2 d.^2]; assert(all(isfinite(out(:))),'Nonfinite Friston terms.');
    case 'matches'
        out=isequal(size(a),size(b)) && all(abs(a(:)-b(:))<=0.5e-6+4*eps*max(1,abs(b(:))));
    otherwise
        error('Unknown confounds operation %s',operation);
end
end
