%% RSSI Fingerprint Database via Ray Tracing (Log-normal Shadowing)
% Build RSSI fingerprints in a 20x15x4 m room with configurable anchors.
% The model uses LOS + single-bounce reflections and log-normal shadowing.

clear; clc; close all;

%% Configurable parameters
roomSize = [20, 15, 4]; % meters (x, y, z)
anchorCount = 3;
anchorHeight = 3.0; % meters

gridResolution = 1.0; % meters
fingerprintHeight = 1.2; % meters (receiver height)

pathLoss = struct('n', 2.0, 'rssi0', -40, 'd0', 1.0);
shadowingStd = 3.0; % dB (log-normal shadowing)
rssiNoiseStd = 1.5; % dB (Gaussian measurement noise)
reflectionLoss = 6.0; % dB per reflection

%% Anchor placement (random along ceiling)
anchorPositions = generateAnchors(roomSize, anchorCount, anchorHeight);

%% Fingerprint grid
[xGrid, yGrid] = meshgrid(0.5:gridResolution:roomSize(1)-0.5, ...
                          0.5:gridResolution:roomSize(2)-0.5);
rxPositions = [xGrid(:), yGrid(:), fingerprintHeight * ones(numel(xGrid), 1)];

%% Compute RSSI fingerprints
rssiDb = buildFingerprintDb(rxPositions, anchorPositions, roomSize, pathLoss, shadowingStd, reflectionLoss, rssiNoiseStd);

fingerprint = struct('roomSize', roomSize, ...
                     'anchorPositions', anchorPositions, ...
                     'rxPositions', rxPositions, ...
                     'rssi', rssiDb, ...
                     'pathLoss', pathLoss, ...
                     'shadowingStd', shadowingStd, ...
                     'reflectionLoss', reflectionLoss, ...
                     'rssiNoiseStd', rssiNoiseStd);

save('rssi_fingerprint_db.mat', 'fingerprint');

%% Visualization
figure('Color', 'w');
scatter3(rxPositions(:,1), rxPositions(:,2), rxPositions(:,3), 20, mean(rssiDb, 2), 'filled');
colorbar; view(2); axis equal; grid on;
title('RSSI Fingerprint Map (mean over anchors)');
xlabel('X (m)'); ylabel('Y (m)');

figure('Color', 'w');
scatter3(anchorPositions(:,1), anchorPositions(:,2), anchorPositions(:,3), 80, 'k', 'filled');
hold on;
scatter3(rxPositions(:,1), rxPositions(:,2), rxPositions(:,3), 10, 'b');
axis equal; grid on;
title('Anchors and Fingerprint Grid');
xlabel('X (m)'); ylabel('Y (m)'); zlabel('Z (m)');

%% Local functions
function anchors = generateAnchors(roomSize, count, height)
    rng(4);
    anchors = [roomSize(1) * rand(count, 1), ...
               roomSize(2) * rand(count, 1), ...
               height * ones(count, 1)];
end

function rssiDb = buildFingerprintDb(rxPos, txPos, roomSize, model, shadowStd, reflLoss, noiseStd)
    numRx = size(rxPos, 1);
    numTx = size(txPos, 1);
    rssiDb = zeros(numRx, numTx);
    for i = 1:numRx
        for j = 1:numTx
            rssiDb(i, j) = rayTracingRssi(rxPos(i, :), txPos(j, :), roomSize, model, shadowStd, reflLoss, noiseStd);
        end
    end
end

function rssi = rayTracingRssi(rx, tx, roomSize, model, shadowStd, reflLoss, noiseStd)
    % LOS component
    dLos = norm(rx - tx);
    dLos = max(dLos, model.d0);
    plLos = model.rssi0 - 10 * model.n * log10(dLos / model.d0);

    % Single-bounce reflections on six walls using image method
    walls = [1 0 0;   % x=0
             1 0 0;   % x=Lx
             0 1 0;   % y=0
             0 1 0;   % y=Ly
             0 0 1;   % z=0
             0 0 1];  % z=Lz

    wallOffsets = [0, roomSize(1), 0, roomSize(2), 0, roomSize(3)];

    reflPowers = zeros(6, 1);
    for k = 1:6
        [txImage, valid] = mirrorPoint(tx, walls(k, :), wallOffsets(k));
        if valid
            dRefl = norm(rx - txImage);
            dRefl = max(dRefl, model.d0);
            reflPowers(k) = model.rssi0 - 10 * model.n * log10(dRefl / model.d0) - reflLoss;
        else
            reflPowers(k) = -Inf;
        end
    end

    % Combine LOS and reflections in linear power domain
    totalPower = 10^(plLos / 10) + sum(10.^(reflPowers / 10));
    rssi = 10 * log10(totalPower);

    % Log-normal shadowing + measurement noise
    rssi = rssi + shadowStd * randn + noiseStd * randn;
end

function [pMirror, valid] = mirrorPoint(p, normal, offset)
    % Plane: normal * x = offset
    n = normal(:);
    if norm(n) == 0
        pMirror = p;
        valid = false;
        return;
    end
    dist = (dot(n, p) - offset) / norm(n)^2;
    pMirror = p - 2 * dist * n';
    valid = true;
end
