% 音频频谱分析程序
% 分析三个音频文件：hello.wav, wind_noise.wav, noise_hello.wav

clear; close all; clc;

% 读取音频文件
try
    [hello, fs_hello] = audioread('hello.wav');
    [wind_noise, fs_wind] = audioread('wind_noise.wav');
    [noise_hello, fs_noise] = audioread('noise_hello.wav');
catch ME
    error('无法读取音频文件，请确保文件存在于当前目录中');
end

% 检查并转换为单声道（如果是多声道）
if size(hello, 2) > 1
    hello = mean(hello, 2); % 取各声道的平均值
    fprintf('hello.wav 已转换为单声道\n');
end

if size(wind_noise, 2) > 1
    wind_noise = mean(wind_noise, 2);
    fprintf('wind_noise.wav 已转换为单声道\n');
end

if size(noise_hello, 2) > 1
    noise_hello = mean(noise_hello, 2);
    fprintf('noise_hello.wav 已转换为单声道\n');
end

% 检查采样率是否一致
if fs_hello ~= fs_wind || fs_hello ~= fs_noise
    warning('采样率不一致，这可能会影响比较分析');
end

% 统一使用第一个音频的采样率
fs = fs_hello;

% 创建图形窗口
figure('Position', [100, 100, 1200, 900]);

%% 1. 原始语音 hello.wav 分析
subplot(3, 4, 1);
plot((0:length(hello)-1)/fs, hello);
title('hello.wav - 时域波形');
xlabel('时间 (s)');
ylabel('幅度');
grid on;

subplot(3, 4, 2);
[P_hello, f_hello] = pwelch(hello, hamming(1024), 512, 1024, fs);
semilogy(f_hello, P_hello);
title('hello.wav - 功率谱密度');
xlabel('频率 (Hz)');
ylabel('功率谱密度');
grid on;

subplot(3, 4, 3);
% 确保输入是列向量
hello = hello(:);
spectrogram(hello, 256, 250, 256, fs, 'yaxis');
title('hello.wav - 语谱图');
colorbar;

%% 2. 风噪声 wind_noise.wav 分析
subplot(3, 4, 5);
plot((0:length(wind_noise)-1)/fs, wind_noise);
title('wind\_noise.wav - 时域波形');
xlabel('时间 (s)');
ylabel('幅度');
grid on;

subplot(3, 4, 6);
[P_wind, f_wind] = pwelch(wind_noise, hamming(1024), 512, 1024, fs);
semilogy(f_wind, P_wind);
title('wind\_noise.wav - 功率谱密度');
xlabel('频率 (Hz)');
ylabel('功率谱密度');
grid on;

subplot(3, 4, 7);
wind_noise = wind_noise(:);
spectrogram(wind_noise, 256, 250, 256, fs, 'yaxis');
title('wind\_noise.wav - 语谱图');
colorbar;

%% 3. 带噪语音 noise_hello.wav 分析
subplot(3, 4, 9);
plot((0:length(noise_hello)-1)/fs, noise_hello);
title('noise\_hello.wav - 时域波形');
xlabel('时间 (s)');
ylabel('幅度');
grid on;

subplot(3, 4, 10);
[P_noise, f_noise] = pwelch(noise_hello, hamming(1024), 512, 1024, fs);
semilogy(f_noise, P_noise);
title('noise\_hello.wav - 功率谱密度');
xlabel('频率 (Hz)');
ylabel('功率谱密度');
grid on;

subplot(3, 4, 11);
noise_hello = noise_hello(:);
spectrogram(noise_hello, 256, 250, 256, fs, 'yaxis');
title('noise\_hello.wav - 语谱图');
colorbar;

%% 4. 频谱对比分析
subplot(3, 4, [4, 8, 12]);
semilogy(f_hello, P_hello, 'b', 'LineWidth', 1.5, 'DisplayName', 'hello.wav');
hold on;
semilogy(f_wind, P_wind, 'r', 'LineWidth', 1.5, 'DisplayName', 'wind\_noise.wav');
semilogy(f_noise, P_noise, 'g', 'LineWidth', 1.5, 'DisplayName', 'noise\_hello.wav');
title('频谱对比');
xlabel('频率 (Hz)');
ylabel('功率谱密度');
legend('show');
grid on;

% 添加总体标题
sgtitle('音频文件频谱分析', 'FontSize', 16, 'FontWeight', 'bold');

%% 额外分析：频带能量分布
fprintf('=== 频带能量分析 ===\n');

% 定义频带（Hz）
bands = [0, 300; 300, 1000; 1000, 3000; 3000, 8000];
band_names = {'低频(0-300Hz)', '中低频(300-1kHz)', '中高频(1-3kHz)', '高频(3-8kHz)'};

for i = 1:size(bands, 1)
    idx_hello = f_hello >= bands(i,1) & f_hello < bands(i,2);
    idx_wind = f_wind >= bands(i,1) & f_wind < bands(i,2);
    idx_noise = f_noise >= bands(i,1) & f_noise < bands(i,2);
    
    energy_hello = sum(P_hello(idx_hello));
    energy_wind = sum(P_wind(idx_wind));
    energy_noise = sum(P_noise(idx_noise));
    
    fprintf('%s:\n', band_names{i});
    fprintf('  hello.wav: %.4f\n', energy_hello);
    fprintf('  wind_noise.wav: %.4f\n', energy_wind);
    fprintf('  noise_hello.wav: %.4f\n', energy_noise);
    fprintf('\n');
end

%% 信噪比估计（如果噪声和信号长度相同）
min_len = min([length(hello), length(wind_noise)]);
if min_len > 0
    % 简单的信噪比计算
    signal_power = mean(hello(1:min_len).^2);
    noise_power = mean(wind_noise(1:min_len).^2);
    if noise_power > 0
        snr_estimate = 10 * log10(signal_power / noise_power);
        fprintf('估计的信噪比: %.2f dB\n', snr_estimate);
    else
        fprintf('噪声功率为零，无法计算信噪比\n');
    end
end

%% 保存分析结果
save('audio_analysis_results.mat', 'P_hello', 'P_wind', 'P_noise', ...
     'f_hello', 'f_wind', 'f_noise', 'fs');

fprintf('分析完成！图形已显示，数据已保存到 audio_analysis_results.mat\n');