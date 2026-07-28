close all;
clear;
clc;

%% ============================================================
% EUV cascaded amplitude-FZP simulation
%
% Outputs:
%   1) Global x-z section from ZP1 -> ZP2 -> focal region
%      - ZP1 to ZP2: DC-suppressed field of ZP1
%      - ZP2 to focal region: DC-suppressed field of both ZP1 and ZP2
%
%   2) DC-suppressed x-y intensity sections at specified z positions
%
% All length units are um unless otherwise stated.
%% ============================================================

%% 1. Sampling parameters
wavelength = 0.0135;       % 13.5 nm
DX = 0.002;                % 2 nm sampling

% 为了支持 x = -600 ~ 600 um 的显示范围，
% 计算窗口必须大于 1200 um，留一点边界缓冲更稳妥
L_total = 1300;            % computational window
Nx = round(L_total / DX);

if mod(Nx, 2) == 0
    Nx = Nx + 1;
end

x_1d = (-floor(Nx/2):floor(Nx/2)) * DX;
k = 2*pi/wavelength;

%% 2. Incident spherical wave at ZP1
z_source = 800000;         % 800 mm
phase_spherical = k*x_1d.^2/(2*z_source);
E_in_1D = exp(1i*phase_spherical);

%% 3. FZP parameters
NA_design = 0.33;
D1 = 800;                  % ZP1 diameter
D2 = 300;                  % ZP2 diameter

f1 = D1/(2*tan(asin(NA_design)));
f2 = D2/(2*tan(asin(NA_design)));

center_transparent = false;

T1 = generate_FZP_1D(x_1d, f1, D1, wavelength, center_transparent);
T2 = generate_FZP_1D(x_1d, f2, D2, wavelength, center_transparent);

%% 4. Propagation and display settings
z12 = 709;                 % ZP1-to-ZP2 spacing

% ------------------------------------------------------------
% Global x-z section
% ------------------------------------------------------------
z_after_max = 280;         % maximum distance displayed after ZP2

dz_before_ZP2 = 2.0;       % ZP1 -> ZP2 axial step
dz_after_ZP2  = 0.5;       % ZP2 -> focus axial step

z_before_axis = 0:dz_before_ZP2:z12;
z_after_axis  = 0:dz_after_ZP2:z_after_max;

x_xz_half_width = 600;     % show x = -600 ~ 600 um
xz_downsample = 100;       % displayed transverse sampling = 0.2 um
xz_dB_range = [-35, 0];

% 归一化方式
% 'segment'：ZP1->ZP2 和 ZP2->focus 两段分别归一化
% 'global' ：整张图统一归一化
xz_normalization = 'segment';

% ------------------------------------------------------------
% Specified x-y planes after ZP2
% ------------------------------------------------------------
target_z_after_ZP2 = [150,175, 200, 215.5, 225, 250];

% Full-field x-y view
xy_half_width = 150;
dx_xy = 0.3;

x_xy = -xy_half_width:dx_xy:xy_half_width;
[X_xy, Y_xy] = meshgrid(x_xy, x_xy);
R_xy = sqrt(X_xy.^2 + Y_xy.^2);

xy_dB_range = [-20, 0];


%% 5. Remove DC terms of both ZP1 and ZP2
aperture1 = double(abs(x_1d) <= D1/2);
aperture2 = double(abs(x_1d) <= D2/2);

T1_mean = mean(T1(aperture1 == 1));
T2_mean = mean(T2(aperture2 == 1));

T1_DC = T1_mean * aperture1;
T2_DC = T2_mean * aperture2;

T1_noDC = T1 - T1_DC;
T2_noDC = T2 - T2_DC;

disp(['ZP1 mean amplitude transmission = ', num2str(T1_mean)]);
disp(['ZP2 mean amplitude transmission = ', num2str(T2_mean)]);
disp('ZP1 -> ZP2: ZP1 DC suppressed.');
disp('After ZP2: both ZP1 and ZP2 DC suppressed.');

%% 6. Fields for propagation
% ------------------------------------------------------------
% ZP1 -> ZP2 : only ZP1 DC removed
% ------------------------------------------------------------
E_after_ZP1_noDC = E_in_1D .* T1_noDC;
E_before_ZP2_noDC = propagate_1D_ASM(E_after_ZP1_noDC, DX, z12, wavelength);

% ------------------------------------------------------------
% ZP2 -> focal region : both ZP1 and ZP2 DC removed
% ------------------------------------------------------------
E_after_ZP2_noDC = E_before_ZP2_noDC .* T2_noDC;

%% 7. Global x-z section
idx_xz_all = find(abs(x_1d) <= x_xz_half_width);
idx_xz = idx_xz_all(1:xz_downsample:end);
x_xz = x_1d(idx_xz);

disp('Calculate DC-suppressed x-z field from ZP1 to ZP2...');
I_before_ZP2 = propagate_scan_1D_ASM( ...
    E_after_ZP1_noDC, DX, z_before_axis, wavelength, idx_xz);

disp('Calculate DC-suppressed x-z field after ZP2...');
I_after_ZP2 = propagate_scan_1D_ASM( ...
    E_after_ZP2_noDC, DX, z_after_axis, wavelength, idx_xz);

% Normalize
% % 统一全局归一化参考
% 从ZP1后到焦点的所有数据只使用一个最大强度参考

global_xz_max = max([ ...
    max(I_before_ZP2(:)), ...
    max(I_after_ZP2(:))]);

I_before_norm = I_before_ZP2 / global_xz_max;
I_after_norm  = I_after_ZP2  / global_xz_max;

% I_before_dB = 10*log10(I_before_norm + 1e-12);
% I_after_dB  = 10*log10(I_after_norm  + 1e-12);

normalization_text = ...
    'All propagation regions use one global intensity reference';

I_before_dB = 10*log10(I_before_norm + 1e-12);
I_after_dB  = 10*log10(I_after_norm  + 1e-12);


% Plot in a single global coordinate system
figure('Position', [70, 90, 1250, 470], 'Color', 'w');

imagesc([z_before_axis(1), z_before_axis(end)], x_xz, I_before_dB.');
hold on;
imagesc(z12 + [z_after_axis(1), z_after_axis(end)], x_xz, I_after_dB.');

set(gca, 'YDir', 'normal', 'FontSize', 13);
colormap hot;
clim(xz_dB_range);

cb = colorbar;
ylabel(cb, 'Normalized intensity (dB)', 'FontSize', 12);

xlabel('Global propagation distance from ZP1, z (\mum)', 'FontSize', 14);
ylabel('Transverse coordinate, x (\mum)', 'FontSize', 14);

title({ ...
    'Global x-z intensity section: ZP1 \rightarrow ZP2 \rightarrow focal region', ...
    'DC-suppressed field before ZP2; DC-suppressed field after ZP2'}, ...
    'FontSize', 14);

xlim([0, z12 + z_after_max]);
ylim([-x_xz_half_width, x_xz_half_width]);

% Mark ZP2 position
xline(z12, 'c--', 'LineWidth', 1.6, ...
    'Label', 'ZP2', ...
    'LabelVerticalAlignment', 'bottom', ...
    'LabelHorizontalAlignment', 'left');

% Mark specified x-y planes in global coordinates
for iz = 1:numel(target_z_after_ZP2)
    z_global_mark = z12 + target_z_after_ZP2(iz);
    if z_global_mark >= z12 && z_global_mark <= z12 + z_after_max
        xline(z_global_mark, 'w:', 'LineWidth', 1.0);
    end
end

text(0.02, 0.95, normalization_text, ...
    'Units', 'normalized', ...
    'Color', 'w', ...
    'FontSize', 11, ...
    'VerticalAlignment', 'top');

hold off;






%% ============================================================
% Export global x-z intensity section
% First row: global z coordinate, um
% First column: x coordinate, um
%% ============================================================
% Export global x-z field using a UNIFORM global z grid
%
% Important:
%   ZP1 -> ZP2 originally uses dz = 2 um
%   ZP2 -> focus originally uses dz = 0.5 um
%
% Before exporting as an Origin matrix, both regions must use
% the same z spacing.
%% ============================================================
% Export global x-z field using a UNIFORM global z grid
% Unified export spacing: 1 um
%% ============================================================

export_folder = 'EUV_FZP_xz_xy_cut_DC_709';

if ~exist(export_folder, 'dir')
    mkdir(export_folder);
end

%% 1. One global intensity reference
% 整个xz图共用一个全局参考
global_xz_reference = max([ ...
    max(I_before_ZP2(:)), ...
    max(I_after_ZP2(:))]);

I_before_global_norm = I_before_ZP2 / global_xz_reference;
I_after_global_norm  = I_after_ZP2  / global_xz_reference;

% % 2. Construct a uniform global z grid
dz_export = 1.0;    % ===== 统一导出采样间距：1 um =====

% ZP1 -> ZP2 的全局z坐标
z_before_export = 0:dz_export:z12;

% ZP2之后的局部z坐标（从1 um开始，避免重复 z=z12）
z_after_local_export = dz_export:dz_export:z_after_max;

% 转换成从ZP1起算的全局z坐标
z_after_global_export = z12 + z_after_local_export;

% 完整全局z坐标
z_global_export = [z_before_export, z_after_global_export];

% % 3. Interpolate two regions separately
% 注意：ZP2前后不能跨边界一起插值，因为物理场定义变了

% ZP1 -> ZP2
I_before_export = interp1( ...
    z_before_axis(:), ...
    I_before_global_norm, ...
    z_before_export(:), ...
    'linear');

% ZP2 -> focus
I_after_export = interp1( ...
    z_after_axis(:), ...
    I_after_global_norm, ...
    z_after_local_export(:), ...
    'linear');

% % 4. Merge the two regions
% I_xz_global_linear:
% 行方向 = z
% 列方向 = x

I_xz_global_linear = [ ...
    I_before_export; ...
    I_after_export];

I_xz_global_dB = 10*log10(I_xz_global_linear + 1e-12);

% % 5. Export pure intensity matrices
% 这里转置后：
% 行方向 = x
% 列方向 = z
% 更适合Origin矩阵图

writematrix( ...
    I_xz_global_dB.', ...
    fullfile(export_folder, ...
    'global_xz_dB_matrix_uniform_1um.csv'));

writematrix( ...
    I_xz_global_linear.', ...
    fullfile(export_folder, ...
    'global_xz_linear_matrix_uniform_1um.csv'));

% % 6. Export coordinate vectors separately
writematrix( ...
    z_global_export(:), ...
    fullfile(export_folder, ...
    'global_xz_z_coordinate_um_uniform_1um.csv'));

writematrix( ...
    x_xz(:), ...
    fullfile(export_folder, ...
    'global_xz_x_coordinate_um.csv'));

% % 7. Export Origin-style matrix with coordinates
% 第一行：z坐标
% 第一列：x坐标
% 其余区域：强度矩阵

xz_origin_dB = nan( ...
    numel(x_xz)+1, ...
    numel(z_global_export)+1);

xz_origin_dB(1, 2:end) = z_global_export;
xz_origin_dB(2:end, 1) = x_xz(:);
xz_origin_dB(2:end, 2:end) = I_xz_global_dB.';

writematrix( ...
    xz_origin_dB, ...
    fullfile(export_folder, ...
    'global_xz_dB_with_coordinates_uniform_1um.csv'));

xz_origin_linear = nan( ...
    numel(x_xz)+1, ...
    numel(z_global_export)+1);

xz_origin_linear(1, 2:end) = z_global_export;
xz_origin_linear(2:end, 1) = x_xz(:);
xz_origin_linear(2:end, 2:end) = I_xz_global_linear.';

writematrix( ...
    xz_origin_linear, ...
    fullfile(export_folder, ...
    'global_xz_linear_with_coordinates_uniform_1um.csv'));

% % 8. Display export information
fprintf('\n========== Global x-z CSV export ==========\n');
fprintf('Global z range       : %.4f to %.4f um\n', ...
    z_global_export(1), z_global_export(end));

fprintf('Common z spacing     : %.4f um\n', ...
    z_global_export(2)-z_global_export(1));

fprintf('ZP2 global position  : %.4f um\n', z12);

fprintf('x range              : %.4f to %.4f um\n', ...
    x_xz(1), x_xz(end));

fprintf('x spacing            : %.4f um\n', ...
    x_xz(2)-x_xz(1));

fprintf('Export matrix size   : %d x %d\n', ...
    size(I_xz_global_dB.', 1), ...
    size(I_xz_global_dB.', 2));

fprintf('ZP2 should appear at %.2f%% of the horizontal axis.\n', ...
    100*z12/(z12 + z_after_max));

fprintf('===========================================\n');



%% 8. DC-suppressed x-y sections after ZP2
num_planes = numel(target_z_after_ZP2);
I_xy_cell = cell(1, num_planes);
global_xy_max = 0;

disp('Calculate DC-suppressed x-y sections after ZP2...');

for iz = 1:num_planes
    z_target = target_z_after_ZP2(iz);

    if abs(z_target) < eps
        E_target_1D = E_after_ZP2_noDC;
    else
        E_target_1D = propagate_1D_ASM( ...
            E_after_ZP2_noDC, DX, z_target, wavelength);
    end

    % Rotational reconstruction of circularly symmetric field
    E_target_2D = interp1(x_1d, E_target_1D, R_xy, 'linear', 0);
    I_target_2D = abs(E_target_2D).^2;

    I_xy_cell{iz} = I_target_2D;
    global_xy_max = max(global_xy_max, max(I_target_2D(:)));
end

n_col = ceil(sqrt(num_planes));
n_row = ceil(num_planes/n_col);

figure('Position', [80, 590, 340*n_col, 310*n_row], 'Color', 'w');
tiledlayout(n_row, n_col, 'TileSpacing', 'compact', 'Padding', 'compact');
% xy_dB_range = [-25, 0];
for iz = 1:num_planes
    nexttile;

    I_xy_norm = I_xy_cell{iz} / global_xy_max;
    I_xy_dB = 10*log10(I_xy_norm + 1e-12);

    imagesc(x_xy, x_xy, I_xy_dB);
    set(gca, 'YDir', 'normal', 'FontSize', 11);
    axis image;
    xlim([-xy_half_width, xy_half_width]);
    ylim([-xy_half_width, xy_half_width]);
    clim(xy_dB_range);
    colormap hot;

    xlabel('x (\mum)');
    ylabel('y (\mum)');
    title(sprintf('z_2 = %.4f \\mum', target_z_after_ZP2(iz)));
end

cb = colorbar;
cb.Layout.Tile = 'east';
ylabel(cb, 'Normalized intensity (dB)', 'FontSize', 12);


%% ============================================================
% Export every specified x-y intensity section
% First row: x coordinate, um
% First column: y coordinate, um
%% ============================================================

for iz = 1:num_planes

    z_target = target_z_after_ZP2(iz);

    % 所有xy平面使用同一个全局参考
    I_xy_norm_export = I_xy_cell{iz} / global_xy_max;
    I_xy_dB_export = 10*log10(I_xy_norm_export + 1e-12);

    % 将小数点替换成p，防止文件名过于混乱
    % 例如213.4762变成213p4762
    z_tag = strrep(sprintf('%.4f', z_target), '.', 'p');

    %% 导出dB矩阵
    xy_export_dB = zeros( ...
        numel(x_xy) + 1, ...
        numel(x_xy) + 1);

    % 第一行是x坐标
    xy_export_dB(1, 2:end) = x_xy;

    % 第一列是y坐标
    xy_export_dB(2:end, 1) = x_xy(:);

    % 数据矩阵
    xy_export_dB(2:end, 2:end) = I_xy_dB_export;

    xy_dB_filename = fullfile( ...
        export_folder, ...
        sprintf('xy_z2_%sum_dB.csv', z_tag));

    writematrix(xy_export_dB, xy_dB_filename);

    %% 导出线性归一化强度矩阵
    xy_export_linear = zeros( ...
        numel(x_xy) + 1, ...
        numel(x_xy) + 1);

    xy_export_linear(1, 2:end) = x_xy;
    xy_export_linear(2:end, 1) = x_xy(:);
    xy_export_linear(2:end, 2:end) = I_xy_norm_export;

    xy_linear_filename = fullfile( ...
        export_folder, ...
        sprintf('xy_z2_%sum_linear_normalized.csv', z_tag));

    writematrix(xy_export_linear, xy_linear_filename);

    disp(['Exported x-y plane at z2 = ', ...
        num2str(z_target), ' um']);
end

%% ============================================================
% High-resolution x-y intensity section at the focal plane
% ============================================================

% 焦平面位置：相对于ZP2后表面
z_focus_after_ZP2 = 215.5;     % um

% 焦点局部xy显示范围
xy_focus_half_width = 0.30;       % +/-0.30 um = +/-300 nm

% 使用原始2 nm采样
dx_focus_xy = DX;                 % DX = 0.002 um = 2 nm

x_focus_xy = ...
    -xy_focus_half_width:dx_focus_xy:xy_focus_half_width;

[X_focus_xy, Y_focus_xy] = ...
    meshgrid(x_focus_xy, x_focus_xy);

R_focus_xy = sqrt(X_focus_xy.^2 + Y_focus_xy.^2);

%% 传播到焦平面
E_focus_1D = propagate_1D_ASM( ...
    E_after_ZP2_noDC, ...
    DX, ...
    z_focus_after_ZP2, ...
    wavelength);

%% 从高采样一维复场旋转重构二维复场
E_focus_2D = interp1( ...
    x_1d, ...
    E_focus_1D, ...
    R_focus_xy, ...
    'linear', ...
    0);

I_focus_2D_raw = abs(E_focus_2D).^2;

% 焦平面局部单独归一化，仅用于清楚显示焦斑
I_focus_2D_norm = ...
    I_focus_2D_raw / max(I_focus_2D_raw(:));

I_focus_2D_dB = ...
    10*log10(I_focus_2D_norm + 1e-12);

%% 1. 线性强度显示
figure( ...
    'Position', [150, 150, 520, 450], ...
    'Color', 'w');

imagesc( ...
    x_focus_xy*1000, ...
    x_focus_xy*1000, ...
    I_focus_2D_norm);

set(gca, ...
    'YDir', 'normal', ...
    'FontSize', 13);

axis image;
colormap hot;
clim([0, 1]);

cb = colorbar;
ylabel(cb, 'Normalized intensity', 'FontSize', 12);

xlabel('x (nm)', 'FontSize', 14);
ylabel('y (nm)', 'FontSize', 14);

title(sprintf( ...
    'High-resolution focal-plane intensity, z_2 = %.4f \\mum', ...
    z_focus_after_ZP2), ...
    'FontSize', 13);

xlim([-xy_focus_half_width, xy_focus_half_width]*1000);
ylim([-xy_focus_half_width, xy_focus_half_width]*1000);

% 半高轮廓线
hold on;

contour( ...
    x_focus_xy*1000, ...
    x_focus_xy*1000, ...
    I_focus_2D_norm, ...
    [0.5, 0.5], ...
    'w--', ...
    'LineWidth', 1.3);

hold off;

%% 2. dB强度显示
figure( ...
    'Position', [700, 150, 520, 450], ...
    'Color', 'w');

imagesc( ...
    x_focus_xy*1000, ...
    x_focus_xy*1000, ...
    I_focus_2D_dB);

set(gca, ...
    'YDir', 'normal', ...
    'FontSize', 13);

axis image;
colormap hot;
clim([-30, 0]);

cb = colorbar;
ylabel(cb, 'Normalized intensity (dB)', 'FontSize', 12);

xlabel('x (nm)', 'FontSize', 14);
ylabel('y (nm)', 'FontSize', 14);

title(sprintf( ...
    'High-resolution focal-plane intensity, z_2 = %.4f \\mum', ...
    z_focus_after_ZP2), ...
    'FontSize', 13);

xlim([-xy_focus_half_width, xy_focus_half_width]*1000);
ylim([-xy_focus_half_width, xy_focus_half_width]*1000);

%% ======================= Helper functions =======================

function T = generate_FZP_1D(x, f, D, lambda, center_transparent)
    phase_profile = pi*x.^2/(lambda*f);

    if center_transparent
        T = double(cos(phase_profile) >= 0);
    else
        T = double(cos(phase_profile) < 0);
    end

    T(abs(x) > D/2) = 0;
end

function E_out = propagate_1D_ASM(E_in, dx, z, lambda)
    N = numel(E_in);

    df = 1/(N*dx);
    f = (-floor(N/2):floor((N-1)/2))*df;

    k = 2*pi/lambda;
    propagating = 1 - (lambda*f).^2;
    valid = propagating >= 0;

    H = zeros(1, N);
    H(valid) = exp(1i*k*z*sqrt(propagating(valid)));

    spectrum_in = fftshift(fft(ifftshift(E_in)));
    E_out = fftshift(ifft(ifftshift(spectrum_in .* H)));
end

function I_scan = propagate_scan_1D_ASM(E_in, dx, z_array, lambda, sample_idx)
    N = numel(E_in);

    df = 1/(N*dx);
    f = (-floor(N/2):floor((N-1)/2))*df;

    k = 2*pi/lambda;
    propagating = 1 - (lambda*f).^2;
    valid = propagating >= 0;

    kz = zeros(1, N);
    kz(valid) = k*sqrt(propagating(valid));

    spectrum_in = fftshift(fft(ifftshift(E_in)));
    I_scan = zeros(numel(z_array), numel(sample_idx));

    for iz = 1:numel(z_array)
        H = zeros(1, N);
        H(valid) = exp(1i*kz(valid)*z_array(iz));

        E_out = fftshift(ifft(ifftshift(spectrum_in .* H)));
        I_scan(iz, :) = abs(E_out(sample_idx)).^2;
    end
end