function cfg = normalization_config()
% 仅指定统一观测归一化及原始配对数据来源，参数从各自 MAT 读取。
cfg.sources={'20261230_222650_136','20261230_223027_579'};
cfg.method='observation_rms';
end
