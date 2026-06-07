%% 不含导频OFDM的车-路信道仿真
clear; clc; close all;

%% 1. OFDM system parameters
params = struct();
params.N_subcarriers = 64;   % 子载波总数
params.N_data = 52;          % 数据子载波数（避开DC和边缘）
params.N_cp = 16;            % 循环前缀长度
params.N_symbols = 16;       % OFDM符号数
params.fs = 10e6;            % 采样率 10MHz
params.fc = 28e9;            % 载波频率 28GHz

%% 2. 生成OFDM发射信号
fprintf('生成OFDM发射信号...\n');
[tx_signal, ofdm_grid] = ofdm_transmitter_no_pilot(params);

fprintf('发射信号长度: %d 采样点\n', length(tx_signal));
fprintf('发射信号功率: %.2f dBm\n', 10*log10(mean(abs(tx_signal).^2)*1000));

%% 3. 车-路信道参数
channel = struct();
channel.fs = params.fs;
channel.fc = params.fc;
channel.range = 100;         % 距离 100米
channel.velocity = 20;       % 相对速度 20 m/s (72 km/h)
channel.snr_db = 20;         % 信噪比 20dB

%% 4. 通过车-路信道
fprintf('\n通过车-路信道...\n');
[rx_signal, channel_info] = road_channel_model(tx_signal, channel);

%% 5. OFDM接收解调（未完成）
[rx_ofdm_grid, rx_constellation] = ofdm_receiver(rx_signal, params);

%% 6. 可视化结果
figure('Position', [50, 50, 1400, 900]);

% 发射频域资源网格
subplot(2,3,1);
imagesc(1:params.N_symbols, 1:params.N_subcarriers, abs(ofdm_grid));
colormap('jet'); colorbar;
xlabel('OFDM符号'); ylabel('子载波序号');
title('发射频域网格（无导频）');
set(gca, 'YDir', 'normal');

% 接收频域资源网格
subplot(2,3,2);
imagesc(1:params.N_symbols, 1:params.N_subcarriers, abs(rx_ofdm_grid));
colorbar;
xlabel('OFDM符号'); ylabel('子载波序号');
title('接收频域网格');
set(gca, 'YDir', 'normal');

% 星座图对比
subplot(2,3,3);
plot(real(rx_constellation(:)), imag(rx_constellation(:)), 'b.', 'MarkerSize', 6);
xlabel('同相分量'); ylabel('正交分量');
title('接收端星座图（未均衡）');
axis tight; grid on;

% 时域波形对比
subplot(2,3,4);
plot(real(tx_signal(1:500)), 'b-', 'LineWidth', 0.8); hold on;
plot(real(rx_signal(1:500)), 'r-', 'LineWidth', 0.8);
xlabel('采样点'); ylabel('幅度');
title('时域波形对比');
legend('发射', '接收');
grid on;

% 频谱对比
subplot(2,3,5);
[psd_tx, f_axis] = pwelch(tx_signal, [], [], [], params.fs);
[psd_rx, ~] = pwelch(rx_signal, [], [], [], params.fs);
plot(f_axis/1e6, 10*log10(psd_tx), 'b-', 'LineWidth', 1.5); hold on;
plot(f_axis/1e6, 10*log10(psd_rx), 'r-', 'LineWidth', 1.5);
xlabel('频率 (MHz)'); ylabel('功率谱密度 (dB)');
title('功率谱密度对比');
legend('发射', '接收');
grid on;
xlim([-5, 5]);

% 信道参数显示
subplot(2,3,6);
text(0.1, 0.9, sprintf('距离: %.0f m', channel_info.range), 'FontSize', 12);
text(0.1, 0.8, sprintf('速度: %.1f m/s (%.1f km/h)', channel_info.velocity, channel_info.velocity*3.6), 'FontSize', 12);
text(0.1, 0.7, sprintf('时延: %.2f μs', channel_info.time_delay*1e6), 'FontSize', 12);
text(0.1, 0.6, sprintf('多普勒: %.1f Hz', channel_info.doppler_shift), 'FontSize', 12);
text(0.1, 0.5, sprintf('路径损耗: %.1f dB', channel_info.path_loss_db), 'FontSize', 12);
text(0.1, 0.4, sprintf('接收功率: %.1f dBm', channel_info.received_power_db), 'FontSize', 12);
text(0.1, 0.3, sprintf('SNR: %.1f dB', channel_info.snr_db), 'FontSize', 12);
axis off;
title('信道参数');

%% 7. 保存结果
save('ofdm_road_channel_results.mat', 'tx_signal', 'rx_signal', 'channel_info', 'params');
fprintf('\n结果已保存到 ofdm_road_channel_results.mat\n');

%% 辅助函数：OFDM接收机
function [rx_ofdm_grid, rx_constellation] = ofdm_receiver(rx_signal, params)
    N_subcarriers = params.N_subcarriers;
    N_cp = params.N_cp;
    N_symbols = params.N_symbols;
    N_data = params.N_data;
    
    symbol_length = N_subcarriers + N_cp;
    data_indices = [7:32, 34:59];  % 与发射端一致
    
    rx_ofdm_grid = zeros(N_subcarriers, N_symbols);
    rx_data_symbols = zeros(N_data, N_symbols);
    
    for sym = 1:N_symbols
        % 提取OFDM符号
        start_idx = (sym-1)*symbol_length + 1;
        symbol_cp = rx_signal(start_idx : start_idx + symbol_length - 1);
        
        % 去除CP
        symbol = symbol_cp(N_cp+1 : end);
        
        % FFT
        freq_symbol = fft(symbol, N_subcarriers);
        freq_symbol = fftshift(freq_symbol);
        
        rx_ofdm_grid(:, sym) = freq_symbol;
        
        % 提取数据子载波
        rx_data_symbols(:, sym) = freq_symbol(data_indices);
    end
    
    rx_constellation = rx_data_symbols(:);
end



%% 不含导频的OFDM发射机
function [tx_signal, ofdm_grid] = ofdm_transmitter_no_pilot(params)
    % 参数
    N_subcarriers = params.N_subcarriers;  % 子载波总数
    N_data = params.N_data;                 % 数据子载波数
    N_symbols = params.N_symbols;           % OFDM符号数
    N_cp = params.N_cp;                     % 循环前缀长度
    
    % 子载波映射：使用除DC外的所有子载波
    % 避开DC子载波（索引33）
    % 使用52个数据子载波（标准OFDM常用配置）
    % 避开DC和边缘保护带
    data_indices = [7:32, 34:59];  % 共52个数据子载波
    
    % 生成随机数据比特
    total_bits = N_data * N_symbols * 2;  % QPSK: 2比特/符号
    data_bits = randi([0,1], total_bits, 1);
    
    % QPSK调制
    data_symbols = qpsk_modulate(data_bits);
    data_symbols = reshape(data_symbols, N_data, N_symbols);
    
    % 子载波映射（无导频）
    ofdm_grid = zeros(N_subcarriers, N_symbols);
    ofdm_grid(data_indices, :) = data_symbols;
    % DC子载波和边缘子载波自动保持为0
    
    % IFFT生成时域信号
    tx_signal = [];
    for sym = 1:N_symbols
        % IFFT之前需要ifftshift将零频移到两端
        ifft_input = ifftshift(ofdm_grid(:, sym));
        time_signal = ifft(ifft_input, N_subcarriers);
        
        % 添加循环前缀
        time_signal_cp = [time_signal(end-N_cp+1:end); time_signal];
        tx_signal = [tx_signal; time_signal_cp];
    end
    
    % 归一化发射功率
    tx_signal = tx_signal / sqrt(mean(abs(tx_signal).^2));
end

function symbols = qpsk_modulate(bits)
    % QPSK调制
    bits_reshape = reshape(bits, 2, []).';
    symbols = (1 - 2*bits_reshape(:,1)) + 1j*(1 - 2*bits_reshape(:,2));
    symbols = symbols / sqrt(2);  % 归一化到单位能量
end


%% 车-路信道模型（单目标）
function [rx_signal, channel_info] = road_channel_model(tx_signal, params)
    % tx_signal: 发射基带信号
    % params: 信道参数
    %   - fs: 采样率 (Hz)
    %   - fc: 载波频率 (Hz)
    %   - range: 目标距离 (m)
    %   - velocity: 相对速度 (m/s)，正值表示靠近
    %   - snr_db: 信噪比 (dB)
    % rx_signal: 接收信号
    % channel_info: 信道信息结构体
    
    fs = params.fs;
    fc = params.fc;
    range = params.range;
    velocity = params.velocity;
    snr_db = params.snr_db;
    
    %% 1. 信道参数计算
    c = 3e8;                     % 光速 (m/s)
    wavelength = c / fc;         % 波长 (m)
    
    % 双程时延（雷达回波）
    time_delay = 2 * range / c;
    
    % 双程多普勒频移
    doppler_shift = 2 * velocity * fc / c;
    
    % 自由空间路径损耗
    % 雷达方程: Pr = Pt * Gt * Gr * λ^2 * σ / ((4π)^3 * R^4)
    rcs = 10;                    % 车辆雷达散射截面 (m²)
    path_loss_linear = (wavelength^2 * rcs) / ((4*pi)^3 * range^4);
    path_loss_db = 10*log10(path_loss_linear);
    
    % 系统增益
    tx_power_dbm = 30;           % 发射功率 30dBm (1W)
    tx_gain_db = 10;             % 发射天线增益 10dB
    rx_gain_db = 10;             % 接收天线增益 10dB
    total_gain_db = tx_power_dbm + tx_gain_db + rx_gain_db + path_loss_db - 30;
    total_gain_linear = 10^(total_gain_db/10);
    
    fprintf('=== 信道参数 ===\n');
    fprintf('时延: %.2f us\n', time_delay*1e6);
    fprintf('多普勒频移: %.2f Hz\n', doppler_shift);
    fprintf('路径损耗: %.1f dB\n', path_loss_db);
    fprintf('总增益: %.1f dB\n', total_gain_db);
    
    %% 2. 通过信道
    N_samples = length(tx_signal);
    t = (0:N_samples-1)' / fs;
    
    % 多普勒相位旋转
    doppler_phase = exp(1j * 2 * pi * doppler_shift * t);
    
    % 时延（使用频域分数时延）
    rx_signal = apply_fractional_delay(tx_signal, time_delay, fs);
    
    % 应用增益和多普勒
    rx_signal = sqrt(total_gain_linear) * rx_signal .* doppler_phase;
    
    % 添加AWGN噪声
    signal_power = mean(abs(rx_signal).^2);
    noise_power = signal_power / (10^(snr_db/10));
    noise = sqrt(noise_power/2) * (randn(N_samples,1) + 1j*randn(N_samples,1));
    rx_signal = rx_signal + noise;
    
    %% 3. 保存信道信息
    channel_info.time_delay = time_delay;
    channel_info.doppler_shift = doppler_shift;
    channel_info.path_loss_db = path_loss_db;
    channel_info.range = range;
    channel_info.velocity = velocity;
    channel_info.received_power_db = 10*log10(mean(abs(rx_signal).^2));
    channel_info.snr_db = snr_db;
end

%% 分数时延实现
function delayed_signal = apply_fractional_delay(signal, delay, fs)
    % 使用频域方法实现分数时延
    N = length(signal);
    
    % FFT
    signal_fft = fft(signal);
    
    % 频率向量
    f = (0:N-1)' * fs / N;
    f = fftshift(f);
    
    % 时延频域响应 H(f) = exp(-j*2πfτ)
    H = exp(-1j * 2 * pi * f * delay);
    
    % 应用时延
    signal_fft_delayed = signal_fft .* ifftshift(H);
    
    % IFFT回时域
    delayed_signal = ifft(signal_fft_delayed);
end
