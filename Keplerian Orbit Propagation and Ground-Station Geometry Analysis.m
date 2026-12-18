clear
clc 
close all


mu = 398600.4418;
Re = 6378.137;
wE = 2*pi/86164;
inc = deg2rad(35);  
a = 8000;  e = 0.01;
w   = deg2rad(20);  
Om = deg2rad(300);
n = sqrt(mu/a^3);  P = 2*pi/n;

% Perifocal -> inertial
R3 = @(x)[cos(x) sin(x) 0; -sin(x) cos(x) 0; 0 0 1];
R1 = @(x)[1 0 0; 0 cos(x) sin(x); 0 -sin(x) cos(x)];
T  = (R3(w)*R1(inc)*R3(Om))';

N = 5000;
t = linspace(0, 10*P, N);
M = n*t;
E = M;

for k = 1:20
    E = E - (E - e*sin(E) - M)./(1 - e*cos(E));
end

nu = 2*atan2(sqrt(1+e)*sin(E/2), sqrt(1-e)*cos(E/2));   % true anomaly
r  = a*(1 - e*cos(E));
Xp = [r.*cos(nu); r.*sin(nu); zeros(1,N)];
X  = T*Xp;

% Earth-fixed (rotation angle grows with time)
g  = wE*t;
Z  = [ cos(g).*X(1,:) + sin(g).*X(2,:); -sin(g).*X(1,:) + cos(g).*X(2,:);  X(3,:) ];
phi   = asind(Z(3,:)./r);
landa = atan2d(Z(2,:), Z(1,:));

% Topocentric (East-North-Up) for a ground station
lat0 = deg2rad(40);  
lon0 = deg2rad(-75);  
GMST0 = 2.345;   % rad
Y = zeros(3,N);

for k = 1:N
    LST = GMST0 + lon0 + wE*t(k);
    Rs  = Re*[cos(lat0)*cos(LST); cos(lat0)*sin(LST); sin(lat0)];
    Tenu = [-sin(LST)                 cos(LST)                 0;
            -sin(lat0)*cos(LST)      -sin(lat0)*sin(LST)       cos(lat0);
             cos(lat0)*cos(LST)       cos(lat0)*sin(LST)       sin(lat0)];
    Y(:,k) = Tenu*(X(:,k) - Rs);
end

figure; plot3(X(1,:),X(2,:),X(3,:)); axis equal; grid on
xlabel x; ylabel y; zlabel z; title('Orbit (inertial)')
figure; plot3(Y(1,:),Y(2,:),Y(3,:)); grid on
xlabel East; ylabel North; zlabel Up; title('Orbit (topocentric ENU)')
figure; plot3(Z(1,:),Z(2,:),Z(3,:)); axis equal; grid on
xlabel x; ylabel y; zlabel z; title('Orbit (Earth-fixed)')
figure; scatter(landa, phi, '.'); grid on
xlabel('longitude (deg)'); ylabel('latitude (deg)'); title('Ground track')