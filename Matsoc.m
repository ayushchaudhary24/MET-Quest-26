
clear; clc;

%% 1. Geometry & Domain Mapping
L = 0.5; W = 0.4; H = 0.4; t = 0.05; 
dx = 0.01; dy = dx; dz = dx;
Nx = round(L/dx) + 1; Ny = round(W/dy) + 1; Nz = round(H/dz) + 1;
nt = round(t/dx);

DomainMap = zeros(Nx, Ny, Nz); % 0=Air, 1=Plate, 2=Rod, 3=Cube

% 8 Cubes (Corners)
DomainMap(1:nt, 1:nt, 1:nt)=3; DomainMap(end-nt+1:end, 1:nt, 1:nt)=3;
DomainMap(1:nt, end-nt+1:end, 1:nt)=3; DomainMap(end-nt+1:end, end-nt+1:end, 1:nt)=3;
DomainMap(1:nt, 1:nt, end-nt+1:end)=3; DomainMap(end-nt+1:end, 1:nt, end-nt+1:end)=3;
DomainMap(1:nt, end-nt+1:end, end-nt+1:end)=3; DomainMap(end-nt+1:end, end-nt+1:end, end-nt+1:end)=3;

% 12 Rods (Edges)
DomainMap(nt+1:end-nt, 1:nt, 1:nt)=2; DomainMap(nt+1:end-nt, end-nt+1:end, 1:nt)=2;      
DomainMap(nt+1:end-nt, 1:nt, end-nt+1:end)=2; DomainMap(nt+1:end-nt, end-nt+1:end, end-nt+1:end)=2; 
DomainMap(1:nt, nt+1:end-nt, 1:nt)=2; DomainMap(end-nt+1:end, nt+1:end-nt, 1:nt)=2;      
DomainMap(1:nt, nt+1:end-nt, end-nt+1:end)=2; DomainMap(end-nt+1:end, nt+1:end-nt, end-nt+1:end)=2; 
DomainMap(1:nt, 1:nt, nt+1:end-nt)=2; DomainMap(end-nt+1:end, 1:nt, nt+1:end-nt)=2;      
DomainMap(1:nt, end-nt+1:end, nt+1:end-nt)=2; DomainMap(end-nt+1:end, end-nt+1:end, nt+1:end-nt)=2;

% 6 Plates (Faces)
DomainMap(nt+1:end-nt, nt+1:end-nt, 1:nt)=1; DomainMap(nt+1:end-nt, nt+1:end-nt, end-nt+1:end)=1; 
DomainMap(1:nt, nt+1:end-nt, nt+1:end-nt)=1; DomainMap(end-nt+1:end, nt+1:end-nt, nt+1:end-nt)=1; 
DomainMap(nt+1:end-nt, 1:nt, nt+1:end-nt)=1; DomainMap(nt+1:end-nt, end-nt+1:end, nt+1:end-nt)=1; 

%% 2. Properties & Initialization (CORRECTED HEATER LOCATION)
k_s = 0.15; k_a = 0.05; h_out = 15; T_amb = 298; 
epsilon = 0.8; sigma = 5.67e-8;
P_total = 3000; 

T = zeros(Nx, Ny, Nz); k_grid = zeros(Nx, Ny, Nz); q_grid = zeros(Nx, Ny, Nz);

% Step 2a: Identify the inner cavity surface to place the heating coils
IsInnerSurface = false(Nx, Ny, Nz);
for i=2:Nx-1
    for j=2:Ny-1
        for k=2:Nz-1
            if DomainMap(i,j,k) > 0 % If it's a solid wall
                % Check if it touches the air cavity (0)
                if DomainMap(i+1,j,k)==0 || DomainMap(i-1,j,k)==0 || ...
                   DomainMap(i,j+1,k)==0 || DomainMap(i,j-1,k)==0 || ...
                   DomainMap(i,j,k+1)==0 || DomainMap(i,j,k-1)==0
                    IsInnerSurface(i,j,k) = true;
                end
            end
        end
    end
end

% Step 2b: Distribute the 3000W evenly across these inner surface nodes
num_heater_nodes = sum(IsInnerSurface(:));
q_vol = P_total / (num_heater_nodes * dx^3);

% Step 2c: Initialize grids
for i=1:Nx
    for j=1:Ny
        for k=1:Nz
            if DomainMap(i,j,k) == 0       
                T(i,j,k) = 773; k_grid(i,j,k) = k_a; q_grid(i,j,k) = 0; % Air
            else                           
                T(i,j,k) = 298; k_grid(i,j,k) = k_s;                    % Solid
                
                % HEATERS MOVED TO INSIDE SURFACE
                if IsInnerSurface(i,j,k)
                    q_grid(i,j,k) = q_vol; 
                else
                    q_grid(i,j,k) = 0; 
                end
            end
        end
    end
end

% Define a smaller 10cm x 10cm door in the center
k_seal=0.8;
door_size = 0.10; 
nodes_door = round(door_size / dy);

% Find the center coordinates
y_center = round(Ny / 2);
z_center = round(Nz / 2);

y_door_start = y_center - round(nodes_door/2);
y_door_end = y_center + round(nodes_door/2);
z_door_start = z_center - round(nodes_door/2);
z_door_end = z_center + round(nodes_door/2);

% Apply the leak ONLY to the perimeter of this tiny hatch
for j = y_door_start:y_door_end
    for k = z_door_start:z_door_end
        % If we are on the edge of the tiny hatch
        if j == y_door_start || j == y_door_end || k == z_door_start || k == z_door_end
            k_grid(Nx-nt:Nx, j, k) = k_seal;
        end
    end
end
%% 3. The Unified Gauss-Seidel Solver
max_iter = 20000; tolerance = 1e-5; err = 1; iter = 0;

while err > tolerance && iter < max_iter
    iter = iter + 1;
    T_old = T;
    
   
    % Step A: Cavity Temperature (Energy-Conserving Radiation Average)
    inner_temps = [];
    for i=2:Nx-1; for j=2:Ny-1; for k=2:Nz-1
        if DomainMap(i,j,k) > 0 % If solid
            if DomainMap(i+1,j,k)==0 || DomainMap(i-1,j,k)==0 || DomainMap(i,j+1,k)==0 || ...
               DomainMap(i,j-1,k)==0 || DomainMap(i,j,k+1)==0 || DomainMap(i,j,k-1)==0
                inner_temps = [inner_temps, T(i,j,k)];
            end
        end
    end; end; end
    T_cavity = (mean(inner_temps.^4))^0.25;
    
    % Step B: Single Unified Loop over ALL nodes
    for i = 1:Nx
        for j = 1:Ny
            for k = 1:Nz
                
                num = q_grid(i,j,k) * dx^2; % Heat generation term
                den = 0;
                
                % X-MINUS DIRECTION
                if i == 1 
                    num = num + (h_out * dx * T_amb); den = den + (h_out * dx);
                else
                    keff = 2*k_grid(i,j,k)*k_grid(i-1,j,k)/(k_grid(i,j,k)+k_grid(i-1,j,k));
                    num = num + keff*T(i-1,j,k); den = den + keff;
                    if DomainMap(i,j,k) > 0 && DomainMap(i-1,j,k) == 0 % Solid facing Air
                        hrad = epsilon*sigma*(T_cavity^2 + T_old(i,j,k)^2)*(T_cavity + T_old(i,j,k));
                        num = num + (hrad * dx * T_cavity); den = den + (hrad * dx);
                    end
                end
                
                % X-PLUS DIRECTION
                if i == Nx 
                    num = num + (h_out * dx * T_amb); den = den + (h_out * dx);
                else
                    keff = 2*k_grid(i,j,k)*k_grid(i+1,j,k)/(k_grid(i,j,k)+k_grid(i+1,j,k));
                    num = num + keff*T(i+1,j,k); den = den + keff;
                    if DomainMap(i,j,k) > 0 && DomainMap(i+1,j,k) == 0
                        hrad = epsilon*sigma*(T_cavity^2 + T_old(i,j,k)^2)*(T_cavity + T_old(i,j,k));
                        num = num + (hrad * dx * T_cavity); den = den + (hrad * dx);
                    end
                end
                
                % Y-MINUS DIRECTION
                if j == 1 
                    num = num + (h_out * dx * T_amb); den = den + (h_out * dx);
                else
                    keff = 2*k_grid(i,j,k)*k_grid(i,j-1,k)/(k_grid(i,j,k)+k_grid(i,j-1,k));
                    num = num + keff*T(i,j-1,k); den = den + keff;
                    if DomainMap(i,j,k) > 0 && DomainMap(i,j-1,k) == 0
                        hrad = epsilon*sigma*(T_cavity^2 + T_old(i,j,k)^2)*(T_cavity + T_old(i,j,k));
                        num = num + (hrad * dx * T_cavity); den = den + (hrad * dx);
                    end
                end
                
                % Y-PLUS DIRECTION
                if j == Ny 
                    num = num + (h_out * dx * T_amb); den = den + (h_out * dx);
                else
                    keff = 2*k_grid(i,j,k)*k_grid(i,j+1,k)/(k_grid(i,j,k)+k_grid(i,j+1,k));
                    num = num + keff*T(i,j+1,k); den = den + keff;
                    if DomainMap(i,j,k) > 0 && DomainMap(i,j+1,k) == 0
                        hrad = epsilon*sigma*(T_cavity^2 + T_old(i,j,k)^2)*(T_cavity + T_old(i,j,k));
                        num = num + (hrad * dx * T_cavity); den = den + (hrad * dx);
                    end
                end
                
                % Z-MINUS DIRECTION 
                if k == 1 
                    num = num + (h_out * dx * T_amb); den = den + (h_out * dx);
                else
                    keff = 2*k_grid(i,j,k)*k_grid(i,j,k-1)/(k_grid(i,j,k)+k_grid(i,j,k-1));
                    num = num + keff*T(i,j,k-1); den = den + keff;
                    if DomainMap(i,j,k) > 0 && DomainMap(i,j,k-1) == 0
                        hrad = epsilon*sigma*(T_cavity^2 + T_old(i,j,k)^2)*(T_cavity + T_old(i,j,k));
                        num = num + (hrad * dx * T_cavity); den = den + (hrad * dx);
                    end
                end
                
                % Z-PLUS DIRECTION 
                if k == Nz 
                    num = num + (h_out * dx * T_amb); den = den + (h_out * dx);
                else
                    keff = 2*k_grid(i,j,k)*k_grid(i,j,k+1)/(k_grid(i,j,k)+k_grid(i,j,k+1));
                    num = num + keff*T(i,j,k+1); den = den + keff;
                    if DomainMap(i,j,k) > 0 && DomainMap(i,j,k+1) == 0
                        hrad = epsilon*sigma*(T_cavity^2 + T_old(i,j,k)^2)*(T_cavity + T_old(i,j,k));
                        num = num + (hrad * dx * T_cavity); den = den + (hrad * dx);
                    end
                end
                
                % FINAL UPDATE
                T(i,j,k) = num / den;
            end
        end
    end
    
    err = max(abs(T(:) - T_old(:)));
    if mod(iter, 50) == 0
        fprintf('Iter: %d, Err: %.4f K, T_cavity: %.1f K\n', iter, err, T_cavity);
    end
end

%% 4. Deliverable Plots for Technical Report

% Extract ONLY the nodes corresponding to the inner cavity (ignoring outer walls)
inner_y_idx = (nt+1):(Ny-nt);
inner_z_idx = (nt+1):(Nz-nt);

T_door_inner = squeeze(T(Nx-nt, inner_y_idx, inner_z_idx));

% Create physical axes for just the inner chamber
Y_inner = linspace(0, W - 2*t, length(inner_y_idx));
Z_inner = linspace(0, H - 2*t, length(inner_z_idx));

figure('Name', 'True Cold Spots at Door Interface', 'Color', 'w');
contourf(Z_inner, Y_inner, T_door_inner, 50, 'LineColor', 'none');
colormap('hot'); 
cb = colorbar;
ylabel(cb, 'Temperature (K)', 'FontSize', 12);
title('Temperature Map: Inner Cavity Face at Door', 'FontSize', 14);
xlabel('Inner Height (m)', 'FontSize', 12); 
ylabel('Inner Width (m)', 'FontSize', 12);
axis equal tight;


figure('Name', '3D Furnace Temperature Slices', 'Color', 'w');

% Create the 3D spatial coordinate grids
[Y_grid, X_grid, Z_grid] = meshgrid(0:dy:W, 0:dx:L, 0:dz:H);

% Define where we want to "cut" the furnace open
x_slice = [L/2, L-dx]; % Cut down the middle, and one right near the door
y_slice = W/2;         % Cut through the center width
z_slice = H/2;         % Cut through the center height

% Generate the 3D slices
h_slice = slice(Y_grid, X_grid, Z_grid, T, y_slice, x_slice, z_slice);

% Formatting to make it look highly professional
set(h_slice, 'EdgeColor', 'none', 'FaceColor', 'interp');
colormap('hot');
cb = colorbar;
ylabel(cb, 'Temperature (K)', 'FontSize', 12);
title('3D Thermal Gradient Map of Muffle Furnace', 'FontSize', 14);
xlabel('Width - Y (m)'); ylabel('Length - X (m)'); zlabel('Height - Z (m)');

% Set a good isometric viewing angle and lock proportions
view(-45, 30);
axis equal tight;
grid on;

% The back wall inner face is at x-index (nt + 1)
back_wall_x = nt + 1;

% Extract the 2D slice for the back wall
T_back_inner = squeeze(T(back_wall_x, inner_y_idx, inner_z_idx));

figure('Name', 'Fully Insulated Back Wall (Control)', 'Color', 'w');
contourf(Z_inner, Y_inner, T_back_inner, 50, 'LineColor', 'none');
colormap('hot'); 
cb = colorbar;
ylabel(cb, 'Temperature (K)', 'FontSize', 12);
title('Temperature Map: Inner Cavity Face at Back Wall', 'FontSize', 14);
xlabel('Inner Height (m)', 'FontSize', 12); 
ylabel('Inner Width (m)', 'FontSize', 12);
axis equal tight;


% Take a slice right through the middle of the furnace length
mid_x = round(Nx / 2); 

% Extract the ENTIRE Y-Z plane at this location, not just the inner indices
T_full_slice = squeeze(T(mid_x, :, :));

% Use the full physical dimensions for the axes
Y_full = 0:dy:W;
Z_full = 0:dz:H;

figure('Name', 'Full Cross-Section: Cavity and Insulation', 'Color', 'w');
contourf(Z_full, Y_full, T_full_slice, 100, 'LineColor', 'none');
colormap('hot'); 
cb = colorbar;
ylabel(cb, 'Temperature (K)', 'FontSize', 12);
title('Full Cross-Section: Thermal Gradient across 5cm Walls', 'FontSize', 14);
xlabel('Total Height (m)', 'FontSize', 12); 
ylabel('Total Width (m)', 'FontSize', 12);
axis equal tight;

% Draw a line to clearly show where the solid wall begins and air ends
hold on;
rectangle('Position', [t, t, H-2*t, W-2*t], 'EdgeColor', 'cyan', 'LineWidth', 1.5, 'LineStyle', '--');
legend('Temperature', 'Inner Cavity Boundary', 'Location', 'northeastoutside');
hold off;

% The inner face of the door is at x-index (Nx - nt)
door_x = Nx - nt;

% Extract the ENTIRE Y-Z plane at the door location
T_door_full = squeeze(T(door_x, :, :));

% Use the full physical dimensions for the axes (already defined in Plot 4)
% Y_full = 0:dy:W;
% Z_full = 0:dz:H;

figure('Name', 'Full Cross-Section: Door Face and Insulation', 'Color', 'w');
contourf(Z_full, Y_full, T_door_full, 100, 'LineColor', 'none');
colormap('hot'); 
cb = colorbar;
ylabel(cb, 'Temperature (K)', 'FontSize', 12);
title('Full Cross-Section: Door Face with Perimeter Leak', 'FontSize', 14);
xlabel('Total Height (m)', 'FontSize', 12); 
ylabel('Total Width (m)', 'FontSize', 12);
axis equal tight;

% Draw a line to clearly show the door plug boundary
hold on;
rectangle('Position', [t, t, H-2*t, W-2*t], 'EdgeColor', 'cyan', 'LineWidth', 1.5, 'LineStyle', '--');
legend('Temperature', 'Door Plug Boundary', 'Location', 'northeastoutside');
hold off;