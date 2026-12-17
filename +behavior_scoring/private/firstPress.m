function [rt,low,high,status] = firstPress(w,trial)
% Estimate the midpoint latency only when the same physical event is first
% under both onset bounds, including the archived one-millisecond guard.
rt=NaN; low=NaN; high=NaN;
if isnan(w.blank), status="missing_blank"; return; end
earliest=w.mark+numel(trial.target)*14000; latest=w.blank-120000;
lo=earliest;
if ~isempty(trial.response)
    eligible=w.ticks>=earliest;
    ts=w.ticks(eligible); bs=w.codes(eligible);
    selected=ts(bs==5 & (cumsum(bs~=5)>0 | trial.response(1)==1));
    if numel(selected)<numel(trial.response), status="insufficient_selection_events"; return; end
    lo=max(lo,selected(numel(trial.response))-trial.elapsed_ms*10);
end
if lo>latest, status="inconsistent_onset_bounds"; return; end
a=find(w.ticks>=lo-10,1); b=find(w.ticks>latest+10,1);
if ~isequal(w.ticks(a),w.ticks(b)), status="ambiguous_first_press"; return; end
if isempty(b), status="no_recall_press"; return; end
if w.ticks(b)>=earliest+120000-10, status="outside_common_response_window"; return; end
low=(w.ticks(b)-latest)/10000; high=(w.ticks(b)-lo)/10000; rt=(low+high)/2; status="verified";
end
