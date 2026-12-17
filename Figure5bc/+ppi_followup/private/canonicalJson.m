function [out,members]=canonicalJson(input)
% Canonical sorted-key CPython JSON spelling of existing Python-written receipts.
% Keep original quoted strings and decimal tokens, including trailing .0 and exponents.
s=char(input); pos=1; [out,members]=parseValue(); skip(); assert(pos>numel(s),'Trailing JSON.');
    function skip()
        while pos<=numel(s) && isspace(s(pos)), pos=pos+1; end
    end
    function [val,obj]=parseValue()
        skip(); assert(pos<=numel(s),'Unexpected JSON end.'); obj=[];
        switch s(pos)
            case '{'
                pos=pos+1; skip(); keys=strings(0,1); labels=strings(0,1); values=strings(0,1);
                if s(pos)~='}'
                    while true
                        key=quoted(); name=string(jsondecode(char(key))); skip();
                        assert(s(pos)==':','Expected colon.'); pos=pos+1;
                        [v,~]=parseValue(); keys(end+1,1)=name; labels(end+1,1)=key; values(end+1,1)=v; %#ok<AGROW>
                        skip(); if s(pos)=='}', break; end
                        assert(s(pos)==',','Expected comma.'); pos=pos+1; skip();
                    end
                end
                pos=pos+1;
                assert(numel(unique(keys))==numel(keys),'Duplicate JSON key.');
                [~,order]=sort(keys);
                val="{"+strjoin(labels(order)+": "+values(order),", ")+"}";
                obj=table(keys,values);
            case '['
                pos=pos+1; skip(); list=strings(0,1);
                if s(pos)~=']'
                    while true
                        [v,~]=parseValue();list(end+1,1)=v; %#ok<AGROW>
                        skip(); if s(pos)==']', break; end
                        assert(s(pos)==',','Expected comma.');pos=pos+1;
                    end
                end
                pos=pos+1;val="["+strjoin(list,", ")+"]";
            case '"'
                val=quoted();
            otherwise
                start=pos;
                while pos<=numel(s) && ~isspace(s(pos)) && ~any(s(pos)==',]}'),pos=pos+1;end
                assert(start<pos,'Invalid scalar JSON value.');val=string(s(start:pos-1));
        end
    end
    function tok=quoted()
        assert(pos<=numel(s) && s(pos)=='"','Expected quoted JSON string.');
        start=pos;pos=pos+1;
        while pos<=numel(s)
            if s(pos)=='"'
                pos=pos+1;tok=string(s(start:pos-1));return
            elseif s(pos)==char(92)
                pos=pos+2;
            else
                pos=pos+1;
            end
        end
        error('Unterminated JSON string.');
    end
end
