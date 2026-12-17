function [names,weights] = contrasts()
names=["Control_learn";"Control_recall";"WM3_learn";"WM3_recall";"WM5_learn";"WM5_recall";...
    "CtrlL-CtrlR";"WM3L-WM3R";"WM5L-WM5R";"WM5L-WM3L";"WM5L-CtrlL";"WM3L-CtrlL";"WM5R-WM3R";"WM5R-CtrlR";"WM3R-CtrlR"];
base=eye(6);
a=[1,3,5,5,5,3,6,6,4]; b=[2,4,6,3,1,1,4,2,2];
weights=[base; base(a,:)-base(b,:)];
end
