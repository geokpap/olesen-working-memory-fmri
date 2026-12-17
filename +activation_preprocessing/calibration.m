function result=calibration(action,varargin)
% Calibrate this installed slicetimer using independent identity, FEAT-default and physical tests.
if strcmp(action,'encoding'), result=encode(varargin{:}); return; end
assert(strcmp(action,'calibration')); binary=varargin{1}; folder=varargin{2}; if ~isfolder(folder), mkdir(folder); end
n=32; tr=2; t=0:99; signal=@(x)100+9*sin(x*.23)+4*cos(x*.071);
h=activation_preprocessing.nifti('template'); data=repmat(reshape(single(signal(t)),1,1,1,100),3,3,n,1);
src=fullfile(folder,'input.nii.gz'); activation_preprocessing.nifti('write',src,data,h);
ascending=fullfile(folder,'ascending.nii.gz'); call({binary,'-i',src,'-o',ascending,'-r','2','-d','3'},'ascending');
[~,asc]=activation_preprocessing.nifti('read',ascending);
frac=zeros(n,1); frac([2:2:n 1:2:n])=(0:n-1)/n;
phys=repmat(reshape(single(signal(frac+t)),1,1,n,100),3,3,1,1);
physical=fullfile(folder,'physical.nii.gz'); activation_preprocessing.nifti('write',physical,phys,h);
checks={}; matches={}; cases={'default','identity','physical'}; conventions={'fraction','midpoint_minus_acquisition','acquisition_minus_midpoint'};
for c=1:3
    conv=conventions{c}; values={((0:n-1)'+.5)/n,.5*ones(n,1),frac}; source={src,src,physical}; metrics=struct('encoding',conv);
    for j=1:3
        label=[conv '_' cases{j}]; timing=fullfile(folder,[label '.txt']); out=fullfile(folder,[label '.nii.gz']);
        activation_preprocessing.support('matrix',timing,encode(values{j},conv),'%.12f');
        call({binary,'-i',source{j},'-o',out,'-r','2','-d','3',['--tcustom=' timing]},label);
        [~,a]=activation_preprocessing.nifti('read',out);
        if j==1, metrics.default_maximum=max(abs(a(:)-asc(:)));
        elseif j==2, metrics.identity_maximum=max(abs(a(:)-double(data(:))));
        else
            err=squeeze(a(1,1,:,11:90))-signal(t(11:90)+.5);
            metrics.physical_rms=sqrt(mean(err(:).^2)); metrics.physical_maximum=max(abs(err(:)));
        end
    end
    metrics.passed=metrics.default_maximum<4e-5 && metrics.identity_maximum<4e-5 && metrics.physical_rms<.03 && metrics.physical_maximum<.08;
    if metrics.passed, matches{end+1}=conv; end %#ok<AGROW>
    checks{end+1}=metrics; %#ok<AGROW>
end
assert(numel(matches)==1,'Installed slicetimer did not uniquely pass calibration: %s',jsonencode(checks));
result=struct('status','CALIBRATED','encoding',matches{1},'checks',{checks},'binary',binary,...
    'binary_sha256',activation_preprocessing.verified_io('stable_sha256',binary),'reference_seconds',tr/2);
olesen.writeJson(result,fullfile(folder,'CALIBRATION.json'));
generated={src,ascending,physical};
for a=1:3, for b=1:3, generated{end+1}=fullfile(folder,[conventions{a} '_' cases{b} '.nii.gz']); end; end %#ok<AGROW>
for j=1:numel(generated), delete(generated{j}); end
    function call(args,name)
        activation_preprocessing.support('command',args,folder,fullfile(folder,[name '.log']));
    end
end
function y=encode(x,c)
switch c
    case 'fraction', y=x;
    case 'midpoint_minus_acquisition', y=.5-x;
    case 'acquisition_minus_midpoint', y=x-.5;
    otherwise, error('Unknown slicetimer convention %s',c);
end
end
