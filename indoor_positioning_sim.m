%% Indoor Positioning Simulation with RSSI + IMU (MATLAB)
% This script builds an indoor map, simulates RSSI and IMU data, and
% applies an EKF to improve positioning accuracy.

clear; clc; close all;

%% Environment parameters
mapSize = [20, 12]; % meters (width, height)
apPositions = [2, 2;
               18, 2;
               2, 10;
               18, 10]; % Access point coordinates
walls = [6 0 6 12;
         12 0 12 12;
         6 6 12 6]; % interior walls (line segments)

pathLoss = struct('n', 2.2, 'rssi0', -40, 'd0', 1.0, 'wallLoss', 4.0); % log-distance model
rssiNoiseStd = 2.0;  % dB
imuNoiseStd = 0.15;  % m/s^2
imuBias = [0.03; -0.02]; % m/s^2 bias

%% Trajectory generation
sampleRate = 10; % Hz
T = 60; % seconds
[t, truePos, trueVel, trueAcc] = generateTrajectory(sampleRate, T, mapSize);

%% RSSI simulation
rssi = simulateRssi(truePos, apPositions, walls, pathLoss, rssiNoiseStd);

%% IMU simulation
imuAcc = trueAcc + imuBias' + imuNoiseStd * randn(size(trueAcc));

%% Dead-reckoning from IMU
[drPos, drVel] = integrateImu(imuAcc, sampleRate, truePos(1, :), trueVel(1, :));

%% RSSI-based position (trilateration)
[rssiPos] = estimatePosFromRssi(rssi, apPositions, pathLoss);

%% EKF fusion
[ekfPos] = ekfFusion(imuAcc, rssi, apPositions, pathLoss, sampleRate, truePos(1, :), trueVel(1, :));

%% Plot results
figure('Color', 'w');
plot(truePos(:,1), truePos(:,2), 'k-', 'LineWidth', 2); hold on;
plot(drPos(:,1), drPos(:,2), 'r--');
plot(rssiPos(:,1), rssiPos(:,2), 'b.');
plot(ekfPos(:,1), ekfPos(:,2), 'g-', 'LineWidth', 1.5);
plot(apPositions(:,1), apPositions(:,2), 'ks', 'MarkerFaceColor', 'y');
plotWalls(walls);
legend('True', 'Dead-Reckoning', 'RSSI-only', 'EKF Fusion', 'APs', 'Location', 'best');
axis equal; xlim([0 mapSize(1)]); ylim([0 mapSize(2)]);
grid on;
title('Indoor Positioning Simulation');
xlabel('X (m)'); ylabel('Y (m)');

%% Error statistics
rmse = @(est) sqrt(mean(sum((est - truePos).^2, 2)));

fprintf('RMSE (Dead-Reckoning): %.2f m\n', rmse(drPos));
fprintf('RMSE (RSSI-only): %.2f m\n', rmse(rssiPos));
fprintf('RMSE (EKF Fusion): %.2f m\n', rmse(ekfPos));

%% Local functions
function [t, pos, vel, acc] = generateTrajectory(sampleRate, T, mapSize)
    t = (0:1/sampleRate:T)';
    numSamples = numel(t);

    waypoints = [2 2;
                 18 2;
                 18 10;
                 2 10;
                 2 2];
    wpTime = linspace(0, T, size(waypoints, 1));
    pos = interp1(wpTime, waypoints, t, 'pchip');

    % Smooth with a simple moving average to avoid sharp turns
    window = 5;
    pos = movmean(pos, window, 1);

    vel = [zeros(1,2); diff(pos) * sampleRate];
    acc = [zeros(1,2); diff(vel) * sampleRate];

    % Keep inside bounds
    pos(:,1) = min(max(pos(:,1), 0.5), mapSize(1)-0.5);
    pos(:,2) = min(max(pos(:,2), 0.5), mapSize(2)-0.5);
end

function rssi = simulateRssi(pos, apPos, walls, model, noiseStd)
    numSamples = size(pos, 1);
    numAps = size(apPos, 1);
    rssi = zeros(numSamples, numAps);
    for i = 1:numSamples
        for j = 1:numAps
            d = norm(pos(i,:) - apPos(j,:));
            d = max(d, model.d0);
            wallCount = countWallCrossings(pos(i,:), apPos(j,:), walls);
            wallPenalty = wallCount * model.wallLoss;
            rssi(i,j) = model.rssi0 - 10 * model.n * log10(d / model.d0) - wallPenalty + noiseStd * randn;
        end
    end
end

function [pos] = estimatePosFromRssi(rssi, apPos, model)
    numSamples = size(rssi, 1);
    numAps = size(apPos, 1);
    pos = zeros(numSamples, 2);

    for i = 1:numSamples
        ranges = model.d0 * 10.^((model.rssi0 - rssi(i,:)) / (10 * model.n));
        % Solve via nonlinear least squares
        obj = @(x) sum((vecnorm(apPos - x, 2, 2)' - ranges).^2);
        pos(i,:) = fminsearch(obj, mean(apPos, 1), optimset('Display', 'off'));
    end
end

function [pos, vel] = integrateImu(acc, sampleRate, initPos, initVel)
    numSamples = size(acc, 1);
    pos = zeros(numSamples, 2);
    vel = zeros(numSamples, 2);
    pos(1,:) = initPos;
    vel(1,:) = initVel;

    dt = 1 / sampleRate;
    for i = 2:numSamples
        vel(i,:) = vel(i-1,:) + acc(i,:) * dt;
        pos(i,:) = pos(i-1,:) + vel(i,:) * dt;
    end
end

function [ekfPos] = ekfFusion(acc, rssi, apPos, model, sampleRate, initPos, initVel)
    numSamples = size(acc, 1);
    numAps = size(apPos, 1);
    dt = 1 / sampleRate;

    % State: [x y vx vy]
    x = [initPos(1); initPos(2); initVel(1); initVel(2)];
    P = diag([1, 1, 0.5, 0.5]);

    Q = diag([0.05, 0.05, 0.2, 0.2]);
    R = (2.5^2) * eye(numAps);

    ekfPos = zeros(numSamples, 2);
    ekfPos(1,:) = initPos;

    for i = 2:numSamples
        % Prediction
        a = acc(i,:)';
        F = [1 0 dt 0;
             0 1 0 dt;
             0 0 1 0;
             0 0 0 1];
        B = [0.5*dt^2 0;
             0 0.5*dt^2;
             dt 0;
             0 dt];
        x = F * x + B * a;
        P = F * P * F' + Q;

        % Measurement update (RSSI -> range)
        ranges = model.d0 * 10.^((model.rssi0 - rssi(i,:)) / (10 * model.n));
        z = ranges';

        h = zeros(numAps, 1);
        H = zeros(numAps, 4);
        for j = 1:numAps
            dx = x(1) - apPos(j,1);
            dy = x(2) - apPos(j,2);
            dist = max(sqrt(dx^2 + dy^2), 0.1);
            h(j) = dist;
            H(j,1) = dx / dist;
            H(j,2) = dy / dist;
        end

        y = z - h;
        S = H * P * H' + R;
        K = P * H' / S;
        x = x + K * y;
        P = (eye(4) - K * H) * P;

        ekfPos(i,:) = x(1:2)';
    end
end

function count = countWallCrossings(p1, p2, walls)
    count = 0;
    for k = 1:size(walls, 1)
        w1 = walls(k, 1:2);
        w2 = walls(k, 3:4);
        if segmentsIntersect(p1, p2, w1, w2)
            count = count + 1;
        end
    end
end

function hit = segmentsIntersect(a, b, c, d)
    hit = (ccw(a, c, d) ~= ccw(b, c, d)) && (ccw(a, b, c) ~= ccw(a, b, d));
end

function val = ccw(p1, p2, p3)
    val = (p3(2) - p1(2)) * (p2(1) - p1(1)) > (p2(2) - p1(2)) * (p3(1) - p1(1));
end

function plotWalls(walls)
    for k = 1:size(walls, 1)
        plot(walls(k, [1 3]), walls(k, [2 4]), 'k-', 'LineWidth', 1.2);
    end
end
