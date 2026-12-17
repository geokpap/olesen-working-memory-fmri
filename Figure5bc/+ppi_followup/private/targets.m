function T = targets()
% The original signed MB-minus-ALL clusters that survived the 2,160-map bound.
seed = ["bilateral_hippocampus"; "posterior_cingulate"; "posterior_cingulate"];
contrast = [14;14;13];
count = [2706;1206;947];
peak = [-8 -92 10; 56 12 10; 10 28 46];
region = ["Hippocampus seed, WM5 minus Control recall cluster"; ...
          "PCC seed, WM5 minus Control recall cluster"; ...
          "PCC seed, WM5 minus WM3 recall cluster"];
T = table(seed,contrast,count,peak,region);
end
