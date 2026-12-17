function figure5Vector(components,slopes,output)
% Native SVG export. No display server, toolboxes, or external graphics tools needed.
[M,B]=figure5Data(components,slopes);
folder=fileparts(output);if ~isempty(folder) && ~isfolder(folder),mkdir(folder);end
fid=fopen(output,'wt','n','UTF-8');assert(fid>=0,'Cannot write SVG.');cl=onCleanup(@()fclose(fid)); %#ok<NASGU>
fprintf(fid,'<svg xmlns="http://www.w3.org/2000/svg" width="1000" height="785" viewBox="0 0 1000 785">\n');
fprintf(fid,'<title>Recall PPI across visits and association with individual WM5 accuracy gain</title><rect width="1000" height="785" fill="white"/>\n');
fprintf(fid,'<g font-family="Arial, Helvetica, sans-serif" fill="#20303b">\n');
color={'#006b99','#9e5103','#566878'};pattern={'none','8 5','2 4'};
seeds={'Hippocampus','PCC','PCC'}; loc={'Occipital','Right frontal','Medial frontal'};
comparator={'Control','Control','WM3'};condition={'WM5','WM3','Control'};groups={'ALL','MB'};
label(22,29,'A',18,'start','bold');label(67,29,'Condition-specific recall coupling across visits',18,'start','bold');
for k=1:3
    lx=68+(k-1)*120;line(lx,56,lx+32,56,color{k},2.2,pattern{k});marker(k,lx+16,56);label(lx+40,61,condition{k},14,'start','normal');
end
for j=1:3
    left=154+(j-1)*281;right=left+233;middle=(left+right)/2;
    label(middle,99,[seeds{j} ' seed'],16,'middle','bold');
    label(middle,120,[loc{j} ' cluster'],14,'middle','normal');
    label(middle,140,['WM5 − ' comparator{j} ' recall'],13,'middle','normal');
    for g=1:2
        top=155+(g-1)*177;base=top+132;
        y=@(value)base-(value+34)*132/49;
        for tick=-30:10:10
            grid='#dfe5e9';if tick==0,grid='#8d9ca5';end
            line(left,y(tick),right,y(tick),grid,.9,'none');
            if j==1,label(left-9,y(tick)+4,sprintf('%d',tick),12,'end','normal');end
        end
        x1=left+25;x2=right-25;
        for k=1:3
            a=y(M(j,g,k,1));b=y(M(j,g,k,2));
            line(x1,a,x2,b,color{k},2.5,pattern{k});marker(k,x1,a);marker(k,x2,b);
        end
        label(x1,base+19,'Earlier',13,'middle','normal');label(x2,base+19,'Later',13,'middle','normal');
        if j==1
            n=[17 22];label(72,top+59,groups{g},17,'middle','bold');label(72,top+80,sprintf('n = %d',n(g)),13,'middle','normal');
        end
    end
end
fprintf(fid,'<text x="0" y="0" transform="translate(25 300) rotate(-90)" font-size="13" text-anchor="middle">PPI coefficient (native units)</text>\n');
line(22,505,975,505,'#c8d2d8',1,'none');
label(22,539,'B',18,'start','bold');label(67,539,'Association with individual WM5 accuracy gain',18,'start','bold');
label(957,568,'Slope [95% CI]',14,'end','normal');
x=@(value)534+value*54;line(x(0),578,x(0),700,'#9eafba',1.2,'5 4');
for j=1:3
    y=594+(j-1)*42;b=x(B(j,1));lo=x(B(j,2));hi=x(B(j,3));
    label(67,y+4,[seeds{j} ' · ' lower(loc{j})],15,'start','normal');
    line(lo,y,hi,y,'#125673',2,'none');line(lo,y-5,lo,y+5,'#125673',1.5,'none');line(hi,y-5,hi,y+5,'#125673',1.5,'none');
    fprintf(fid,'<circle cx="%.4f" cy="%.4f" r="4.7" fill="#125673"/>\n',b,y);
    label(957,y+4,strrep(sprintf('%.2f [%.2f, %.2f]',B(j,:)),'-','−'),15,'end','normal');
end
line(x(-3.7),709,x(3.7),709,'#9eafba',1,'none');
for tick=-3:3,line(x(tick),709,x(tick),715,'#9eafba',1,'none');label(x(tick),733,sprintf('%d',tick),13,'middle','normal');end
label(x(0),761,'Accuracy gain (percentage points) per 10-unit decrease in WM5 PPI',13,'middle','normal');
fprintf(fid,'</g></svg>\n');
    function label(xp,yp,s,sizept,anchor,weight)
        fprintf(fid,'<text x="%.4f" y="%.4f" font-size="%.2f" text-anchor="%s" font-weight="%s">%s</text>\n',xp,yp,sizept,anchor,weight,s);
    end
    function line(xa,ya,xb,yb,c,width,dash)
        fprintf(fid,'<line x1="%.4f" y1="%.4f" x2="%.4f" y2="%.4f" stroke="%s" stroke-width="%.2f" stroke-dasharray="%s"/>\n',xa,ya,xb,yb,c,width,dash);
    end
    function marker(k,xp,yp)
        if k==1
            fprintf(fid,'<circle cx="%.4f" cy="%.4f" r="4.8" fill="%s" stroke="white"/>\n',xp,yp,color{k});
        elseif k==2
            fprintf(fid,'<polygon points="%.4f,%.4f %.4f,%.4f %.4f,%.4f" fill="%s" stroke="white"/>\n',xp,yp-5,xp-5.3,yp+4.5,xp+5.3,yp+4.5,color{k});
        else
            fprintf(fid,'<rect x="%.4f" y="%.4f" width="8.6" height="8.6" fill="%s" stroke="white"/>\n',xp-4.3,yp-4.3,color{k});
        end
    end
end
