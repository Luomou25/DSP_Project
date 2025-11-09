clear all; close all; clc;

%% I. 读取语音信号并降采样
% 读取yes.wave文件
[y, Fs_original] = audioread('yes.wav');

% 如果信号是立体声，转换为单声道
if size(y, 2) > 1
    y = mean(y, 2);
end

fprintf('原始采样频率: %.1f Hz\n', Fs_original);
fprintf('原始信号长度: %.2f 秒\n', length(y)/Fs_original);

% 降采样到12kHz
downsample_factor = 4; % 48000/4 = 12000 Hz
Fs = Fs_original / downsample_factor;
y = downsample(y, downsample_factor);

% 确保y是列向量
y = y(:);

% 创建时间向量
t = (0:length(y)-1)/Fs;
t = t(:);

fprintf('降采样后采样频率: %.1f Hz\n', Fs);
fprintf('降采样后信号长度: %.2f 秒\n', length(y)/Fs);
fprintf('信号点数: %d\n', length(y));

%% II. 频谱分析 - 不同窗函数对比
N = length(y);
f = (0:N/2) * Fs/N;
f = f(:);

% 使用不同窗函数
windows = {'矩形窗', '汉明窗', '汉宁窗', '布莱克曼窗'};
window_functions = {@rectwin, @hamming, @hanning, @blackman};

% 图1: 原始信号时域
figure('Position', [100, 100, 800, 400]);
plot(t, y, 'b', 'LineWidth', 1.5);
title('原始语音信号时域波形');
xlabel('时间 (s)'); ylabel('幅度');
grid on;

% 分别绘制不同窗函数的频谱
for i = 1:length(windows)
    figure('Position', [100, 100, 800, 400]);
    
    % 应用窗函数
    win_func = window_functions{i};
    win = win_func(N);
    y_windowed = y .* win;
    
    % 计算频谱
    Y_windowed = fft(y_windowed);
    Y_mag_windowed = abs(Y_windowed(1:N/2+1));
    
    % 绘制频谱
    plot(f, Y_mag_windowed, 'LineWidth', 1.5);
    title(sprintf('%s频谱', windows{i}));
    xlabel('频率 (Hz)'); ylabel('幅度');
    grid on;
end

% 找到主要频率成分
Y_rect = fft(y .* rectwin(N));
Y_mag_rect = abs(Y_rect(1:N/2+1));
[max_val, max_idx] = maxk(Y_mag_rect, 5);
f_peak = f(max_idx);
fprintf('主要频率成分: ');
fprintf('%.0f Hz ', f_peak);
fprintf('\n');

% 图6: 时频谱（使用汉明窗）
figure('Position', [100, 100, 1000, 600]);
y_spectrogram = y(:);
spectrogram(y_spectrogram, hamming(256), 200, 256, Fs, 'yaxis');
title('原始信号时频谱（汉明窗）');
colorbar;

%% III. 添加干扰噪声
% 单一频率噪声（高频）
f_single_noise = 3000;

% 多频率噪声（高频）
f_multi_noise = [2500, 3200, 3500];
A_multi_noise = [0.03, 0.025, 0.02];

% 生成噪声信号
single_noise = 0.04 * sin(2*pi*f_single_noise*t);
single_noise = single_noise(:);

multi_noise = zeros(size(y));
for i = 1:length(f_multi_noise)
    noise_component = A_multi_noise(i) * sin(2*pi*f_multi_noise(i)*t);
    multi_noise = multi_noise + noise_component(:);
end
multi_noise = multi_noise(:);

% 组合所有噪声
total_noise = single_noise + multi_noise;
total_noise = total_noise(:);

% 加噪信号
y_noisy = y + total_noise;
y_noisy = y_noisy(:);

% 计算加噪信号频谱
Y_noisy = fft(y_noisy .* hamming(N));
Y_noisy_mag = abs(Y_noisy(1:N/2+1));

% 图7: 加噪信号
figure('Position', [100, 100, 800, 400]);
plot(t, y_noisy, 'r', 'LineWidth', 1.5);
title('加噪信号');
xlabel('时间 (s)'); ylabel('幅度');
xlim([0, min(0.5, max(t))]);
grid on;

% 图8: 加噪频谱
figure('Position', [100, 100, 800, 400]);
plot(f, Y_noisy_mag, 'r', 'LineWidth', 1.5);
title('加噪信号频谱');
xlabel('频率 (Hz)'); ylabel('幅度');
grid on;

% 图9: 噪声频谱
figure('Position', [100, 100, 800, 400]);
noise_spectrum = abs(fft(total_noise .* hamming(N)));
plot(f, noise_spectrum(1:N/2+1), 'm', 'LineWidth', 1.5);
title('噪声频谱');
xlabel('频率 (Hz)'); ylabel('幅度');
grid on;

% 图10: 加噪信号时频谱
figure('Position', [100, 100, 1000, 600]);
y_noisy_spectrogram = y_noisy(:);
spectrogram(y_noisy_spectrogram, 256, 200, 256, Fs, 'yaxis');
title('加噪信号时频谱');
colorbar;

%% IV. IIR滤波器设计（巴特沃斯）
fprintf('\n=== IIR滤波器设计（巴特沃斯）===\n');

% 设计参数
fc_iir = 1000;  % 截止频率 1kHz
order_iir = 6;  % 滤波器阶数

% 设计巴特沃斯低通滤波器
[b_iir, a_iir] = butter(order_iir, fc_iir/(Fs/2), 'low');

fprintf('IIR滤波器: 截止频率 = %.0f Hz, 阶数 = %d\n', fc_iir, order_iir);

% 应用IIR滤波器
y_iir = filter(b_iir, a_iir, y_noisy);
y_iir = y_iir(:);

% IIR滤波器特性分析
[h_iir, w_iir] = freqz(b_iir, a_iir, 1024, Fs);

% 图11: IIR滤波器幅频响应
figure('Position', [100, 100, 800, 400]);
plot(w_iir, 20*log10(abs(h_iir)), 'b', 'LineWidth', 2);
title('IIR滤波器幅频响应（巴特沃斯）');
xlabel('频率 (Hz)'); ylabel('幅度 (dB)');
grid on;
xlim([0, Fs/2]);

% 图12: IIR滤波器相频响应
figure('Position', [100, 100, 800, 400]);
plot(w_iir, angle(h_iir), 'b', 'LineWidth', 2);
title('IIR滤波器相频响应');
xlabel('频率 (Hz)'); ylabel('相位 (rad)');
grid on;
xlim([0, Fs/2]);

% 图13: IIR滤波器群延迟
figure('Position', [100, 100, 800, 400]);
[gd_iir, w_gd_iir] = grpdelay(b_iir, a_iir, 1024, Fs);
plot(w_gd_iir, gd_iir, 'b', 'LineWidth', 2);
title('IIR滤波器群延迟');
xlabel('频率 (Hz)'); ylabel('采样点数');
grid on;
xlim([0, Fs/2]);

% 图14: IIR滤波器零极点图
figure('Position', [100, 100, 600, 600]);
zplane(b_iir, a_iir);
title('IIR滤波器零极点图');

%% V. FIR滤波器设计
fprintf('\n=== FIR滤波器设计 ===\n');

% 设计参数
fc_fir = 1000;  % 截止频率 1kHz
order_fir = 64; % FIR滤波器阶数（通常需要更高阶数）

% 设计FIR滤波器（使用汉明窗）
b_fir = fir1(order_fir, fc_fir/(Fs/2), 'low');
a_fir = 1; % FIR滤波器分母系数为1

fprintf('FIR滤波器: 截止频率 = %.0f Hz, 阶数 = %d\n', fc_fir, order_fir);

% 应用FIR滤波器
y_fir = filter(b_fir, a_fir, y_noisy);
y_fir = y_fir(:);

% FIR滤波器特性分析
[h_fir, w_fir] = freqz(b_fir, a_fir, 1024, Fs);

% 图15: FIR滤波器幅频响应
figure('Position', [100, 100, 800, 400]);
plot(w_fir, 20*log10(abs(h_fir)), 'r', 'LineWidth', 2);
title('FIR滤波器幅频响应（汉明窗）');
xlabel('频率 (Hz)'); ylabel('幅度 (dB)');
grid on;
xlim([0, Fs/2]);

% 图16: FIR滤波器相频响应
figure('Position', [100, 100, 800, 400]);
plot(w_fir, angle(h_fir), 'r', 'LineWidth', 2);
title('FIR滤波器相频响应');
xlabel('频率 (Hz)'); ylabel('相位 (rad)');
grid on;
xlim([0, Fs/2]);

% 图17: FIR滤波器群延迟
figure('Position', [100, 100, 800, 400]);
[gd_fir, w_gd_fir] = grpdelay(b_fir, a_fir, 1024, Fs);
plot(w_gd_fir, gd_fir, 'r', 'LineWidth', 2);
title('FIR滤波器群延迟');
xlabel('频率 (Hz)'); ylabel('采样点数');
grid on;
xlim([0, Fs/2]);

% 图18: FIR滤波器零极点图
figure('Position', [100, 100, 600, 600]);
zplane(b_fir, a_fir);
title('FIR滤波器零极点图');

% 图19: FIR滤波器冲激响应
figure('Position', [100, 100, 800, 400]);
stem(0:order_fir, b_fir, 'filled', 'MarkerSize', 3);
title('FIR滤波器冲激响应');
xlabel('采样点'); ylabel('幅度');
grid on;

%% VI. 滤波效果分析
% 计算处理后的频谱
Y_iir = fft(y_iir .* hamming(N));
Y_iir_mag = abs(Y_iir(1:N/2+1));

Y_fir = fft(y_fir .* hamming(N));
Y_fir_mag = abs(Y_fir(1:N/2+1));

% 计算信噪比改善
signal_power = var(y);

noise_power_before = var(y_noisy - y);
noise_power_iir = var(y_iir - y);
noise_power_fir = var(y_fir - y);

SNR_before = 10*log10(signal_power / noise_power_before);
SNR_iir = 10*log10(signal_power / noise_power_iir);
SNR_fir = 10*log10(signal_power / noise_power_fir);

SNR_improvement_iir = SNR_iir - SNR_before;
SNR_improvement_fir = SNR_fir - SNR_before;

% 图20: IIR滤波后信号
figure('Position', [100, 100, 800, 400]);
plot(t, y_iir, 'g', 'LineWidth', 1.5);
title('IIR滤波后信号');
xlabel('时间 (s)'); ylabel('幅度');
xlim([0.1, min(0.4, max(t))]);
grid on;

% 图21: FIR滤波后信号
figure('Position', [100, 100, 800, 400]);
plot(t, y_fir, 'm', 'LineWidth', 1.5);
title('FIR滤波后信号');
xlabel('时间 (s)'); ylabel('幅度');
xlim([0.1, min(0.4, max(t))]);
grid on;

% 图22: IIR滤波后频谱
figure('Position', [100, 100, 800, 400]);
plot(f, Y_iir_mag, 'g', 'LineWidth', 1.5);
title('IIR滤波后信号频谱');
xlabel('频率 (Hz)'); ylabel('幅度');
grid on;

% 图23: FIR滤波后频谱
figure('Position', [100, 100, 800, 400]);
plot(f, Y_fir_mag, 'm', 'LineWidth', 1.5);
title('FIR滤波后信号频谱');
xlabel('频率 (Hz)'); ylabel('幅度');
grid on;

% 图24: 信噪比改善对比
figure('Position', [100, 100, 800, 400]);
bar([SNR_before, SNR_iir, SNR_fir, SNR_improvement_iir, SNR_improvement_fir], ...
    'FaceColor', [0.2 0.6 0.8]);
set(gca, 'XTickLabel', {'滤波前', 'IIR滤波后', 'FIR滤波后', 'IIR改善', 'FIR改善'});
ylabel('SNR (dB)');
title('IIR与FIR滤波器信噪比改善对比');
grid on;
% 添加数值标签
values = [SNR_before, SNR_iir, SNR_fir, SNR_improvement_iir, SNR_improvement_fir];
for i = 1:length(values)
    text(i, values(i) + 0.5, sprintf('%.2f dB', values(i)), ...
        'HorizontalAlignment', 'center', 'FontWeight', 'bold', 'FontSize', 8);
end

% 图25: IIR滤波后时频谱
figure('Position', [100, 100, 1000, 600]);
y_iir_spectrogram = y_iir(:);
spectrogram(y_iir_spectrogram, 256, 200, 256, Fs, 'yaxis');
title('IIR滤波后信号时频谱');
colorbar;

% 图26: FIR滤波后时频谱
figure('Position', [100, 100, 1000, 600]);
y_fir_spectrogram = y_fir(:);
spectrogram(y_fir_spectrogram, 256, 200, 256, Fs, 'yaxis');
title('FIR滤波后信号时频谱');
colorbar;

%% VII. 滤波器特性对比
% 图27: IIR与FIR滤波器幅频响应对比
figure('Position', [100, 100, 1000, 500]);
subplot(1,2,1);
plot(w_iir, 20*log10(abs(h_iir)), 'b', 'LineWidth', 2);
hold on;
plot(w_fir, 20*log10(abs(h_fir)), 'r', 'LineWidth', 2);
legend('IIR滤波器', 'FIR滤波器', 'Location', 'best');
title('幅频响应对比');
xlabel('频率 (Hz)'); ylabel('幅度 (dB)');
grid on;
xlim([0, Fs/2]);

subplot(1,2,2);
plot(w_iir, angle(h_iir), 'b', 'LineWidth', 2);
hold on;
plot(w_fir, angle(h_fir), 'r', 'LineWidth', 2);
legend('IIR滤波器', 'FIR滤波器', 'Location', 'best');
title('相频响应对比');
xlabel('频率 (Hz)'); ylabel('相位 (rad)');
grid on;
xlim([0, Fs/2]);

% 图28: IIR与FIR滤波器群延迟对比
figure('Position', [100, 100, 800, 400]);
plot(w_gd_iir, gd_iir, 'b', 'LineWidth', 2);
hold on;
plot(w_gd_fir, gd_fir, 'r', 'LineWidth', 2);
legend('IIR滤波器', 'FIR滤波器', 'Location', 'best');
title('群延迟对比');
xlabel('频率 (Hz)'); ylabel('采样点数');
grid on;
xlim([0, Fs/2]);

%% VIII. 结果保存和输出
fprintf('\n=== 项目完成情况总结 ===\n');
fprintf('✓ I. 信号选择: 使用语音信号"yes.wav"，降采样到12kHz\n');
fprintf('✓ II. 频谱分析: 对比矩形窗、汉明窗、汉宁窗、布莱克曼窗\n');
fprintf('✓ III. 添加干扰: 添加2.5-3.5kHz高频噪声\n');
fprintf('✓ IV. 滤波器设计: 设计IIR(巴特沃斯)和FIR(汉明窗)滤波器\n');
fprintf('✓ V. 效果评估: 对比IIR和FIR滤波器性能\n');

fprintf('\n=== 技术指标 ===\n');
fprintf('原始采样率: %.1f Hz\n', Fs_original);
fprintf('处理采样率: %.1f Hz\n', Fs);
fprintf('信号长度: %.2f 秒\n', length(y)/Fs);
fprintf('主要语音频率: %.0f-%.0f Hz\n', min(f_peak), max(f_peak));
fprintf('噪声频率: %.0f, %.0f, %.0f, %.0f Hz\n', f_single_noise, f_multi_noise);
fprintf('IIR滤波器: %d阶巴特沃斯低通，截止频率%.0f Hz\n', order_iir, fc_iir);
fprintf('FIR滤波器: %d阶汉明窗低通，截止频率%.0f Hz\n', order_fir, fc_fir);
fprintf('IIR信噪比改善: %.2f dB\n', SNR_improvement_iir);
fprintf('FIR信噪比改善: %.2f dB\n', SNR_improvement_fir);

% 保存处理后的音频文件
clean = y / max(abs(y));
noisy = y_noisy / max(abs(y_noisy));
filtered_iir = y_iir / max(abs(y_iir));
filtered_fir = y_fir / max(abs(y_fir));

audiowrite('clean_yes.wav', clean, Fs);
audiowrite('noisy_yes.wav', noisy, Fs);
audiowrite('filtered_iir_yes.wav', filtered_iir, Fs);
audiowrite('filtered_fir_yes.wav', filtered_fir, Fs);

fprintf('\n=== 生成文件 ===\n');
fprintf('clean_yes.wav - 原始语音\n');
fprintf('noisy_yes.wav - 加噪语音\n');
fprintf('filtered_iir_yes.wav - IIR滤波后语音\n');
fprintf('filtered_fir_yes.wav - FIR滤波后语音\n');

fprintf('\n=== 听觉测试命令 ===\n');
fprintf('sound(clean, Fs);        %% 原始语音\n');
fprintf('pause(%.1f);\n', length(clean)/Fs + 0.5);
fprintf('sound(noisy, Fs);        %% 加噪语音\n');
fprintf('pause(%.1f);\n', length(noisy)/Fs + 0.5);
fprintf('sound(filtered_iir, Fs); %% IIR滤波后语音\n');
fprintf('pause(%.1f);\n', length(filtered_iir)/Fs + 0.5);
fprintf('sound(filtered_fir, Fs); %% FIR滤波后语音\n');

%% IX. 项目总结
fprintf('\n=== 窗函数对比总结 ===\n');
fprintf('矩形窗: 主瓣最窄，但旁瓣衰减较差，频谱泄露严重\n');
fprintf('汉明窗: 主瓣较宽，旁瓣衰减较好，综合性能优秀\n');
fprintf('汉宁窗: 旁瓣衰减优于汉明窗，但主瓣更宽\n');
fprintf('布莱克曼窗: 旁瓣衰减最好，但主瓣最宽\n');

fprintf('\n=== IIR与FIR滤波器对比总结 ===\n');
fprintf('IIR滤波器优点:\n');
fprintf('  - 阶数低，计算效率高\n');
fprintf('  - 相同性能下所需的阶数远低于FIR\n');
fprintf('  - 过渡带较陡峭\n');
fprintf('IIR滤波器缺点:\n');
fprintf('  - 相位响应非线性\n');
fprintf('  - 可能稳定性问题\n');
fprintf('  - 群延迟随频率变化\n\n');

fprintf('FIR滤波器优点:\n');
fprintf('  - 线性相位响应\n');
fprintf('  - 绝对稳定\n');
fprintf('  - 设计灵活\n');
fprintf('FIR滤波器缺点:\n');
fprintf('  - 阶数高，计算量大\n');
fprintf('  - 过渡带相对较宽\n');
fprintf('  - 需要更多内存\n');

fprintf('\n=== 性能对比 ===\n');
fprintf('IIR滤波器: SNR改善 = %.2f dB\n', SNR_improvement_iir);
fprintf('FIR滤波器: SNR改善 = %.2f dB\n', SNR_improvement_fir);

fprintf('\n=== 生成的图表 ===\n');
fprintf('图1: 原始信号时域波形\n');
fprintf('图2-5: 不同窗函数频谱分析\n');
fprintf('图6: 时频谱分析\n');
fprintf('图7-10: 噪声分析\n');
fprintf('图11-14: IIR滤波器特性\n');
fprintf('图15-19: FIR滤波器特性\n');
fprintf('图20-26: 滤波效果分析\n');
fprintf('图27-28: IIR与FIR滤波器对比\n');
