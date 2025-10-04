% ---------- 辅助函数 ----------
function val = getfield_safe(s, fname)
    if isfield(s, fname)
        val = s.(fname);
        if ischar(val)
            % do nothing
        elseif isempty(val)
            val = NaN;
        end
    else
        if endsWith(fname, '_test')
            val = '';
        else
            val = NaN;
        end
    end
end
