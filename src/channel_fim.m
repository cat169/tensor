function J = channel_fim(params, Omega, cfg)
% 输入真值或估计值，输出每径按米、UE、RIS x、RIS z 排列的等效信息。
[S, D] = channel_response(params, Omega, cfg);
rho = params.rho(params.active_ids);

%% 联合消除复增益，保留跨路径信息
D = D .* repelem(rho(:).', 4);
[Q, ~] = qr(S, 0);
projected = D - Q * (Q' * D);
J = (2 / params.noise_var) * real(projected' * projected);
J = (J + J.') / 2;
end
