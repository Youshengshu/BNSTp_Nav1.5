function [mean_val, sem_val, n_val] = get_stat_values(data_cell, idx)
    % 获取指定索引的统计量
    if idx <= length(data_cell) && ~isempty(data_cell{idx})
        mean_val = mean(data_cell{idx});
        sem_val = std(data_cell{idx}) / sqrt(length(data_cell{idx}));
        n_val = length(data_cell{idx});
    else
        mean_val = NaN;
        sem_val = NaN;
        n_val = 0;
    end
end