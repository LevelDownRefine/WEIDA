function Phase_BOLD = original_phase(filtered)
% 封装 WEiDA 原版相位语句，输入为已滤波的脑区 × 时间信号。
% 出处：https://github.com/chenfei-ye/WEIDA-DBS/blob/2e20b0bc956e6eb0eb8e06e2aaf00a93b014e72c/WEiDA_fix_cluster.m#L19-L26
[N_areas, Tmax] = size(filtered);
Phase_BOLD=zeros(N_areas,Tmax);
for seed=1:N_areas
    signal_filt = filtered(seed,:);
    Phase_BOLD(seed,:) = angle(hilbert(signal_filt));
end
end
