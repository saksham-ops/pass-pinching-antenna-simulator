function [W, tx_power] = PASS_ZFBeamformer(P, h_eff)
%PASS_ZFBEAMFORMER  Zero-Forcing transmit beamformer (Wang 2025 §III-D).
%
%  Given the effective channel matrix Ψ = [h_eff_1 ... h_eff_K] ∈ C^{N×K}
%  the ZF beamforming matrix is (Wang eq.58):
%
%    W = Ψ · (Ψ^H · Ψ)^{-1} · P^{1/2}
%
%  with optimal power allocation (Wang eq.63):
%    P_k^opt = γ_k · σ²_k
%
%  Inputs:
%   P       – parameters struct
%   h_eff   – [N×K] effective combined channel matrix
%
%  Outputs:
%   W          – [N×K] beamforming matrix
%   tx_power   – total transmit power [W]
% -------------------------------------------------------------------------

[N, K] = size(h_eff);

% Minimum power allocation (Wang eq.63)
P_opt = P.gamma * P.sigma2 * ones(K,1);   % scalar γ × σ² per user

Psi  = h_eff;   % [N×K]  Ψ

% Regularised pseudo-inverse to avoid ill-conditioning
reg  = 1e-10 * trace(Psi*Psi') / N;
PsiH = Psi';
A    = PsiH * Psi + reg * eye(K);

if rcond(A) < 1e-12
    % Fall back to Moore-Penrose pseudoinverse
    W_unnorm = Psi * pinv(PsiH * Psi) * diag(sqrt(P_opt));
else
    W_unnorm = Psi * (A \ eye(K)) * diag(sqrt(P_opt));
end

W = W_unnorm;
tx_power = sum(sum(abs(W).^2));
end
