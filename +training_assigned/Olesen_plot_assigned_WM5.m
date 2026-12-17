function Olesen_plot_assigned_WM5(transitionFile, pdfFile)
% Plot exact five-location recall at the two primary assessments.
% transitionFile is a tab-separated file with the four columns
% group, before_correct, after_correct, people. One row per occupied pair.
% All children contributed six scored WM5 trials at each assessment.
% Example: Olesen_plot_assigned_WM5('assigned_transitions.tsv','WM5.pdf')

values = readTransitions(transitionFile);
groups = {'ALL','MB'};
peak = max(values(:));
fig = figure('Visible','off','Color','white','Units','inches', ...
    'Position',[1 1 7.1 3.87],'PaperUnits','inches', ...
    'PaperSize',[7.1 3.87],'PaperPosition',[0 0 7.1 3.87]);
closeFigure = onCleanup(@() close(fig));
font = 'Helvetica';
fontScale = 1;
if exist('OCTAVE_VERSION','builtin') && strcmp(graphics_toolkit(fig),'gnuplot')
    % Octave's gnuplot pdfcairo driver maps requested sizes to 2/3-point units.
    fontScale = 1.5;
end
edge = [0.85 0.87 0.88];
for j = 1:2
    % Distances are in figure fractions. Fixed data aspect keeps cells square.
    ax = axes('Parent',fig,'Position',[0.100+0.483*(j-1),0.249,0.332,0.610]);
    hold(ax,'on');
    for before = 0:6
        for after = 0:6
            count = values(after+1,before+1,j);
            tint = [1 1 1];
            color = [0.10 0.14 0.16];
            if count > 0
                mix = (count-1)/max(1,peak-1);
                tint = (1-mix)*[0.81 0.89 0.94] + mix*[0.13 0.32 0.47];
                if mix > 0.55, color = [1 1 1]; end
            end
            rectangle('Parent',ax,'Position',[before-.5 after-.5 1 1], ...
                'FaceColor',tint,'EdgeColor',edge,'LineWidth',0.40);
            if count > 0
                text(ax,before,after,num2str(count),'HorizontalAlignment','center', ...
                    'VerticalAlignment','middle','FontName',font,'FontSize',9*fontScale, ...
                    'FontWeight','bold','Color',color);
            end
        end
    end
    % Draw the diagonal last, so neighboring cells cannot obscure the outline.
    for score = 0:6
        rectangle('Parent',ax,'Position',[score-.48 score-.48 .96 .96], ...
            'FaceColor','none','EdgeColor',[0.35 0.39 0.41],'LineWidth',0.85);
    end
    axis(ax,'equal');
    set(ax,'XLim',[-.5 6.5],'YLim',[-.5 6.5],'XTick',0:6,'YTick',0:6, ...
        'TickDir','out','TickLength',[0.012 0.012],'LineWidth',0.55, ...
        'FontName',font,'FontSize',8*fontScale,'XColor',[.12 .12 .12], ...
        'YColor',[.12 .12 .12],'Color','white','Box','off');
    title(ax,sprintf('%s (n = %d)',groups{j},sum(sum(values(:,:,j)))), ...
        'FontName',font,'FontSize',11*fontScale,'FontWeight','bold');
    xlabel(ax,'Correct sequences before','FontName',font,'FontSize',9*fontScale);
    ylabel(ax,'Correct sequences after','FontName',font,'FontSize',9*fontScale);
end
% One short shared key explains both the labels and the no-change diagonal.
key = axes('Parent',fig,'Position',[0 0 1 1],'Visible','off','XLim',[0 1],'YLim',[0 1]);
text(key,.5,.065,'Numbers count participants. Outlined cells indicate unchanged scores.', ...
    'HorizontalAlignment','center','VerticalAlignment','middle', ...
    'FontName',font,'FontSize',8*fontScale,'Color',[.18 .18 .18]);
[folder,~,ext] = fileparts(pdfFile);
assert(strcmpi(ext,'.pdf'),'Use a PDF output filename.');
if ~isempty(folder) && ~isfolder(folder), mkdir(folder); end
if exist('OCTAVE_VERSION','builtin')
    print(fig,pdfFile,'-dpdfcairo');
else
    print(fig,pdfFile,'-dpdf','-painters');
end
end

function values = readTransitions(path)
fid = fopen(path,'rt');
assert(fid>=0,'Cannot open the transition count table.');
closeFile = onCleanup(@() fclose(fid));
header = fgetl(fid);
assert(ischar(header) && strcmp(strtrim(header),sprintf('group\tbefore_correct\tafter_correct\tpeople')), ...
    'Expected group, before_correct, after_correct and people columns in that order.');
values = zeros(7,7,2);
while true
    line = fgetl(fid);
    if ~ischar(line), break; end
    if isempty(strtrim(line)), continue; end
    fields = strsplit(strtrim(line),sprintf('\t'),'CollapseDelimiters',false);
    assert(numel(fields)==4,'Expected four fields per transition.');
    g = find(strcmp(fields{1},{'ALL','MB'}),1);
    nums = cellfun(@str2double,fields(2:4));
    assert(~isempty(g) && all(isfinite(nums)) && all(nums==fix(nums)) ...
        && all(nums(1:2)>=0 & nums(1:2)<=6) && nums(3)>0,'Invalid transition.');
    i = nums(2)+1; j = nums(1)+1;
    assert(values(i,j,g)==0,'Duplicate earlier/later score pair in this diagnosis.');
    values(i,j,g) = nums(3);
end
for g = 1:2
    assert(any(any(values(:,:,g))),'A diagnosis has no scored participants.');
end
end
