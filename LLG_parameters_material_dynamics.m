
%Landau-Lifshitz characterization of materials

clear; clc; close all;


%Mat Parameters
%name, gamma (rad/s/T), alpha (damping), Ms (A/m), Hex (A/m)
materials = struct();

%YIG: very low damping
materials(1).name  = 'YIG';
materials(1).gamma = 1.76e11;       
materials(1).alpha = 2e-4;      %(mid quality YIG damping)    
materials(1).Ms    = 1.4e5;         
materials(1).Hex   = 0;             
materials(1).color = [0.2 0.6 1.0];

%Permalloy (Ni80Fe20, high magnetic permeability)
materials(2).name  = 'Permalloy';
materials(2).gamma = 1.85e11;
materials(2).alpha = 8e-3;
materials(2).Ms    = 8.6e5;
materials(2).Hex   = 400;
materials(2).color = [1.0 0.4 0.2];

%CoFeB
materials(3).name  = 'CoFeB';
materials(3).gamma = 1.83e11;
materials(3).alpha = 5e-3;
materials(3).Ms    = 1.2e6;
materials(3).Hex   = 800;
materials(3).color = [0.2 0.8 0.3];

%Nickel
materials(4).name  = 'Nickel';
materials(4).gamma = 1.76e11;
materials(4).alpha = 0.064;
materials(4).Ms    = 4.8e5;
materials(4).Hex   = 0;
materials(4).color = [0.8 0.2 0.8];

%Iron (ferromagnetic below 1043K)
materials(5).name  = 'Iron';
materials(5).gamma = 1.86e11;
materials(5).alpha = 0.002;
materials(5).Ms    = 1.71e6;
materials(5).Hex   = 0;
materials(5).color = [0.9 0.7 0.1];

mu0 = 4*pi*1e-7; %free space permeability

%% LLG definition and parameters

fprintf('LLG Parameters by Material');
fprintf('%-12s | %-8s | %-8s | %-12s | %-15s\n', ...
    'Material','alpha','gamma','Ms (A/m)','FMR freq. (GHz)');
fprintf('%s\n', repmat('_',1,65));

H_bias = 1e4;  %this is bias field in A/m, also equal to about ~12.6 mT)

for i = 1:length(materials)
    m   = materials(i);
    %Thin-film Kittel formula for FMR frequency 
    H_eff_fmr = H_bias + m.Hex;
    f_fmr = (m.gamma / (2*pi)) * sqrt(H_eff_fmr * (H_eff_fmr + m.Ms));
    materials(i).f_fmr = f_fmr;
    fprintf('%-12s | %-8.4f | %-8.3e | %-12.2e | %-10.4f GHz\n', ...
        m.name, m.alpha, m.gamma, m.Ms, f_fmr/1e9);
end

%% LLG Euler integration

H0   = [0, 0, H_bias];   %bias field along the z axis
dt     = 5e-14;
tmaxes = [6e-12, 6e-12, 6e-12, 6e-12, 6e-12];  %YIG, Permalloy, CoFeB, Nickel, Iron behavior at the ultrafast transient range

figure('Name','Ultrafast LLG Magnetisation Regime','Color','w','Position',[100 100 1400 500]);

for i = 1:length(materials)
    m       = materials(i);
    gam_eff = m.gamma / (1 + m.alpha^2);

    tmax = tmaxes(i);
    t    = 0:dt:tmax;
    N    = length(t);

    %primary magnetisation 
    M = m.Ms * [sin(0.4), 0, cos(0.4)];

    Mz_t = zeros(1, N);
    Mx_t = zeros(1, N);

    for k = 1:N
        H_eff = H0 + m.Hex*[0,0,1];

        k1 = llg_rhs(M,           H_eff, gam_eff, m.alpha, m.Ms);
        k2 = llg_rhs(M + dt/2*k1, H_eff, gam_eff, m.alpha, m.Ms);
        k3 = llg_rhs(M + dt/2*k2, H_eff, gam_eff, m.alpha, m.Ms);
        k4 = llg_rhs(M + dt*k3,   H_eff, gam_eff, m.alpha, m.Ms);

        M = M + (dt/6)*(k1 + 2*k2 + 2*k3 + k4);
        M = M * (m.Ms / norm(M));

        Mz_t(k) = M(3);
        Mx_t(k) = M(1);
    end

    subplot(1, length(materials), i);
    stride = max(1, round(N/2000));
    plot(t(1:stride:end)*1e9, Mx_t(1:stride:end)/m.Ms, 'Color', m.color, 'LineWidth', 1.2);
    title(m.name, 'FontSize', 11, 'FontWeight', 'bold');
    xlabel('Time in ns'); ylabel('M_x / M_s');
    grid on;
    text(0.05, 0.9, sprintf('\\alpha = %.4f', m.alpha), ...
        'Units','normalized','FontSize',9,'Color',m.color*0.8);
end
sgtitle('LLG Magnetisation Precession (M_x vs. Time)', 'FontSize', 14, 'FontWeight', 'bold');
%% Eff. microwave field vs. frequency 
%χ(ω) diverges near fmr to spin-wave stop gaps

f_range = linspace(0.1e9, 30e9, 5000);  %0.1 to 30GHz range 
omega   = 2*pi*f_range;

figure('Name','Effective field & susceptibility','Color','w','Position',[100 650 1400 500]);

subplot(1,2,1); hold on;
title('Re[\chi(\omega)] vs. freq', 'FontSize',12,'FontWeight','bold');

subplot(1,2,2); hold on;
title('Im[\chi(\omega)] vs. freq.', 'FontSize',12,'FontWeight','bold');

stop_gap_table = {};

for i = 1:length(materials)
    m      = materials(i);
    H_dc   = H_bias + m.Hex;
    omega0 = m.gamma * mu0 * (H_dc / mu0 + m.Ms/2);  %kittel resonance

    %chi = omega_M * omega_0 / (omega_0^2 - omega^2 - i*alpha*omega*omega_0)
    omega_M = m.gamma * mu0 * m.Ms;
    omega_r = m.gamma * mu0 * H_dc;

    denom   = (omega_r^2 - omega.^2) - 1j * m.alpha .* omega .* omega_r;
    chi     = omega_M .* omega_r ./ denom;

    chi_re  = real(chi);
    chi_im  = imag(chi);

    %peak stop gap region 
    [~, idx_fmr] = max(abs(chi_im));
    f_fmr_hz = f_range(idx_fmr);

    delta_f = m.alpha * f_fmr_hz;
    stop_gap_table{end+1} = sprintf('%-12s | f_FMR = %6.3f GHz | Stop-gap Δf = %6.4f GHz', ...
        m.name, f_fmr_hz/1e9, delta_f/1e9);

    subplot(1,2,1);
    plot(f_range/1e9, chi_re, 'Color', m.color, 'LineWidth', 1.5, 'DisplayName', m.name);
    xline(f_fmr_hz/1e9, '--', 'Color', m.color, 'Alpha', 0.5, 'HandleVisibility', 'off');

    subplot(1,2,2);
    plot(f_range/1e9, chi_im, 'Color', m.color, 'LineWidth', 1.5, 'DisplayName', m.name);
    xline(f_fmr_hz/1e9, '--', 'Color', m.color, 'Alpha', 0.5, 'HandleVisibility', 'off');
    
end

subplot(1,2,1);
xlabel('Frequency (GHz)'); ylabel('Re[\chi]');
legend('Location','northwest','FontSize',8); grid on; ylim([-8 8]);

subplot(1,2,2);
xlabel('Frequency (GHz)'); ylabel('Im[\chi]');
legend('Location','northeast','FontSize',8); grid on; ylim([0 10]); xlim([0 1]);

sgtitle('Susceptibility per material (H_{bias} = 10 kA/m)', 'FontSize', 13, 'FontWeight', 'bold');

%% Eff. microwave vs. saturation magnetisation thresholds

Ms_range = linspace(0.5e5, 2.0e6, 500);  %sweep ms
H_ext    = H_bias;

figure('Name','Effective Field vs Ms','Color','w','Position',[600 300 900 550]);
hold on;

%fmr as func of ms 
for i = 1:length(materials)
    m = materials(i);
    f_vs_Ms = (m.gamma / (2*pi)) .* sqrt(H_ext .* (H_ext + Ms_range));
    plot(Ms_range/1e6, f_vs_Ms/1e9, 'Color', m.color, 'LineWidth', 2, 'DisplayName', m.name);

    
    scatter(m.Ms/1e6, m.f_fmr/1e9, 80, 'filled', 'MarkerFaceColor', m.color, ...
        'MarkerEdgeColor', 'k', 'HandleVisibility','off');
    text(m.Ms/1e6 + 0.02, m.f_fmr/1e9, sprintf(' %s\n(%.2f GHz)', m.name, m.f_fmr/1e9), ...
        'FontSize', 8, 'Color', m.color*0.75);
end

%reference lines 
xlabel('Saturation Magnetisation M_s (MA/m)', 'FontSize', 12);
ylabel('Fmr Frequency (GHz)',                 'FontSize', 12);
title('Kittel Fmr Freq. vs. M_s for H_{bias} = 10 kA/m', 'FontSize', 13, 'FontWeight', 'bold');
legend('Location', 'northwest', 'FontSize', 9); grid on;
