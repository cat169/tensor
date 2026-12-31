function samples = complex_normal(varargin)
% 噪声与因子初值共用的单位方差圆对称复高斯采样。
samples = (randn(varargin{:}) + 1i * randn(varargin{:})) / sqrt(2);
end
