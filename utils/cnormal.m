function Z = cnormal(varargin)
% 按给定尺寸生成单位方差圆对称复高斯数组。
Z=(randn(varargin{:})+1i*randn(varargin{:}))/sqrt(2);
end
