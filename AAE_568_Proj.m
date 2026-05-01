%% AAE 568 Final Project
clc; clear; close all

%% Physical Constants

g = 9.81; % [m/s^2]  Gravitational acceleration
m = 4;    % [kg]     Drone mass
l = 0.15; % [m]      Drone motor moment arm
I = 1;    % [kg*m^2] Drone moment of inertia

%% Define Baseball Trajectory from Physics & Geometry

% Initial position
b0 = [-4 0]; % [m]

% Initial velocity
v0 = 14.2; % [m/s]

% Launch angle
th0.d = 80;               % [deg]
th0.r = th0.d * (pi/180); % [rad]

% (Semi-Continuous) Time
dt.c = 1e-4;            % [s]
tf = 2/g*v0*sin(th0.r); % [s] Time to hit ground
t.c = (0:dt.c:tf)';     % [s]

% Calculate baseball trajectory from dynamics
b.c = [v0*cos(th0.r)*t.c + b0(1) -g/2*t.c.^2 + (v0*sin(th0.r))*t.c];

% Calculate baseball trajectory from geometry
b.g = [b.c(:,1) -g/(2*(v0*cos(th0.r))^2)*(b.c(:,1)-b0(1)).^2 + tan(th0.r)*(b.c(:,1)-b0(1))];

% Vector for initial and final conditions
BCs = [b0; 2/g*v0^2*sin(th0.r)*cos(th0.r) + b0(1) 0];

% Grid of horizontal points between baseball launch and landing
Xgrid = linspace(BCs(1,1),BCs(2,1),1000);

%% Baseball State Space Dynamics (Continuous)

%%%%% Initial conditions %%%%%
ICs.b = [b0(1); v0*cos(th0.r); 0; v0*sin(th0.r)];

%%%%% Baseball dynamics %%%%%
A.bc = [0 1 0 0 ; ...
        0 0 0 0 ; ...
        0 0 0 1 ; ...
        0 0 0 0];

B.bc = [0;0;0;-1];

%%%%% Baseball process noise %%%%%
vari.b = 1.5^2;       % [(m/s^2)^2] Baseball process variance 
sig.b = sqrt(vari.b); % [m/s^2]     Baseball process std. dev.

C.bc = [0 0 ; ...
        1 0 ; ...
        0 0 ; ...
        0 1];

%% Baseball State Space Dynamics (Discrete)

%%%%% Discrete time definition %%%%%
dt.d = 1e-2;        % [s]
t.d = (0:dt.d:tf)'; % [s]
N = length(t.d);    % # of discrete time steps

%%%%% Discrete-time state space matrices %%%%%
T = dt.d; % [s]

A.bd = [1 T 0 0 ; ...
        0 1 0 0 ; ...
        0 0 1 T ; ...
        0 0 0 1];

B.bd = [0;0;0;T];

C.bd = [T^2/2     0 ; ...
        T         0 ; ...
        0     T^2/2 ; ...
        0         T];

%%%%% Baseball lidar measurements and noise %%%%%
% From Figure 13 of https://uknowledge.uky.edu/cgi/viewcontent.cgi?article=1249&context=bae_facpub
vari.l.x = 0.05^2;           % [m^2] Horizontal lidar variance
vari.l.y = 0.05^2;           % [m^2] Vertical   lidar variance

sig.l.x = sqrt(vari.l.x); % [m]   Horizontal lidar std. dev.
sig.l.y = sqrt(vari.l.y); % [m]   Vertical   lidar std. dev.

R.b = diag([vari.l.x vari.l.y]); % Measurement weighting matrix

%%%%% Baseball measurement matrix %%%%%
H.b = [1 0 0 0 ; ...
       0 0 1 0];

%%%%% Baseball measurement noise matrix %%%%%
G.b = [1 0 ; ...
       0 1];

%% Define Drone Parameters

% Drone initial position
d0 = [0 10]; % [m]
ICs.d = [d0(1); d0(2); 0; 0; 0; 0];

% Detection and Keepout Zone radii
R.DZ = 8; % [m]
R.KZ = 2; % [m]

% Detection and Keepout Zone boundary coordinates
cir.DZ = circplot(d0(1),d0(2),R.DZ,0,0);
cir.KZ = circplot(d0(1),d0(2),R.KZ,0,0);

% Nonlinear state equation (f)
f = @(x,u) [x(4)                           ; ...
            x(5)                           ; ...
            x(6)                           ; ...
            -1/m*(u(1)+u(2))*sin(x(3))     ; ...
             1/m*(u(1)+u(2))*cos(x(3)) - g ; ...
             l/I*(u(2)-u(1))              ];

% Define inputs
u.s = zeros(2,length(t.c)); % Pre-allocate control input array
u0 = [m*g/2;m*g/2];
u.s(:,1) = u0;

% Calculate jacobian matrix
x = sym('x', [6, 1]);

% Measurement equation (h)
% h = @(x)[x(1);x(2);x(3)];
% h = @(x)[x(4);x(5);x(6)];
h = @(x)[x(1);x(2);x(4);x(5);x(6)];

% Jacobian matrix for measurement equation (constant because measurements are just the three position states)
% H.d = [1 0 0 0 0 0 ; ...
%        0 1 0 0 0 0 ; ...
%        0 0 1 0 0 0];      Position measurements

% H.d = [0 0 0 1 0 0 ; ...
%        0 0 0 0 1 0 ; ...
%        0 0 0 0 0 1];        % Velocity measurements

H.d = [1 0 0 0 0 0 ; ...
       0 1 0 0 0 0 ; ...
       0 0 0 1 0 0 ; ...
       0 0 0 0 1 0 ; ...
       0 0 0 0 0 1];        % GNSS + accel + gyro measurements

G.d = [1 0 0 0 0 ; ...
       0 1 0 0 0 ; ...
       0 0 1 0 0 ; ...
       0 0 0 1 0 ; ...
       0 0 0 0 1];          % GNSS + accel + gyro measurements

% G.d = [0 0 0 ; ...
%        0 0 0 ; ...
%        0 0 0 ; ...
%        1 0 0 ; ...
%        0 1 0 ; ...
%        0 0 1];

% Continuous-time drone A matrix
function Ad_t = Ajaco_con(m,phi,u)
Ad_t = [0 0  0                            1 0 0 ; ...
        0 0  0                            0 1 0 ; ...
        0 0  0                            0 0 1 ; ...
        0 0 -1/m*(u(1,1)+u(2,1))*cos(phi) 0 0 0 ; ...
        0 0 -1/m*(u(1,1)+u(2,1))*sin(phi) 0 0 0 ; ...
        0 0  0                            0 0 0];
end

% Continuous-time drone B matrix
function Bd_t = Bjaco_con(m,l,I,phi)
Bd_t = [0             0            ; ...
        0             0            ; ...
        0             0            ; ...
       -1/m*sin(phi) -1/m*sin(phi) ; ...
        1/m*cos(phi)  1/m*cos(phi) ; ...
       -l/I           l/I         ];
end

% Discrete-time drone A matrix
function Ad_k = Ajaco_dis(m,phi,u,T)
Ad_k = [1 0  0                            T 0 0 ; ...
        0 1  0                            0 T 0 ; ...
        0 0  1                            0 0 T ; ...
        0 0 -T/m*(u(1,1)+u(2,1))*cos(phi) 1 0 0 ; ...
        0 0 -T/m*(u(1,1)+u(2,1))*sin(phi) 0 1 0 ; ...
        0 0  0                            0 0 1];
end

% Discrete-time drone B matrix
function Bd_k = Bjaco_dis(m,l,I,phi,T)
Bd_k = [0             0            ; ...
        0             0            ; ...
        0             0            ; ...
       -T/m*sin(phi) -T/m*sin(phi) ; ...
        T/m*cos(phi)  T/m*cos(phi) ; ...
       -l*T/I         l*T/I       ];
end

%%%%% Drone Measurements and Process Noise
% Variances of the process and measurement noise (wk and vk)
q.v = 0.001^2;
q.phi = 0.0001^2;
% r = 0.1^2;

r.GNSS = 0.3450^2; % [m^2]
r.vx   = 0.2750^2; % [(m/s)^2]
r.vy   = 0.4000^2; % [(m/s)^2]
r.gy   = 0.0014^2; % [(rad/s)^2]

% Q.e = diag([0 0 0 q q q]);
Q.e = diag([0 0 0 q.v q.v q.phi]);
% R.e = r*eye(3);
% R.e = 1e-6*eye(3);
R.e = diag([r.GNSS r.GNSS r.vx r.vy r.gy]);

%% Define Lidar Measurements

% Measurement noise characteristics
mu.l.x = 0; % [m] Horizontal lidar mean
mu.l.y = 0; % [m] Vertical   lidar mean

% Create noise-corrupted baseball position measurements
b.d = downsample(b.c,dt.d/dt.c); % True discrete-time positions

noise.x = sqrt(sig.l.x)*randn(N,1); % Horizontal noise
noise.y = sqrt(sig.l.y)*randn(N,1); % Vertical   noise

ver.vari.x = var(noise.x); % Verify horizontal lidar variance
ver.vari.y = var(noise.y); % Verify vertical   lidar variance

b.n = [b.d(:,1) + noise.x ...
       b.d(:,2) + noise.y]; % Noisey positions

%% Drone Control Setup

% LQR weighting matrices
Q.c = diag([1500 ...
            1500 ...
            0.01  ...
            1  ...
            1  ...
            0.01]);

R.c = diag([1 1]);

%% Optimal Routing (for Reference)

%%%%% d2p %%%%%
% Calculate distance between drone and parabola
d2p.dist = sqrt((d0(1)-b.c(:,1)).^2 + (d0(2)-b.c(:,2)).^2);

% Find minimum drone-to-parabola distance and index
[d2p.min,d2p.minidx] = min(d2p.dist);
d2p.pt = [b.c(d2p.minidx,1) b.c(d2p.minidx,2)]; % Min d2p point coords

%%%%% m2k %%%%%
% Calculate distance between minimum d2p point and KoZ
m2k.dist = sqrt((b.c(d2p.minidx,1)-cir.KZ.x).^2 + (b.c(d2p.minidx,2)-cir.KZ.y).^2);

% Find minimum distance & index from min d2p point to KoZ
[m2k.min,m2k.minidx] = min(m2k.dist);
m2k.pt = [cir.KZ.x(m2k.minidx) cir.KZ.y(m2k.minidx)]; % Min m2k point coords

%%%%% m2m %%%%%
% Calculate min-to-min distances (horizontal & vertical)
m2m.dist = d2p.pt - m2k.pt;

% Route drone from current position based on min-to-min distances
df = d0 + m2m.dist;

%% Simulation Initialization
t.syn(1,:) = [t.c(1) t.d(1)]; % Initialization: Continuous-discrete time synchronization

% % Pre-allocate storage arrays
% y.d = zeros(3,N);
% d.s = zeros(6,N+1);
d.e = zeros(6,length(t.c));
% P.d = zeros(6,N+1);

b.s(:,1) = ICs.b;             % Initialization: Baseball states (true)
b.e(:,1) = NaN([4 1]);        % Initialization: Baseball state estimate

d.s(:,1) = ICs.d;             % Initialization: Drone states (true)
d.e(:,1) = ICs.d;             % Initialization: Drone state estimate (assume that drone estimate has converged at t0)

d2b.t(1) = sqrt((d.s(1,1)-b.s(1,1))^2 + (d.s(2,1)-b.s(3,1))^2); % Initialization: Drone-to-baseball distance (true)

y.b(:,1)   = NaN([2 1]);                   % Initialization: Baseball measurements
% y.d(:,1)   = [d0';0] + sqrt(r)*randn(3,1); % Initialization: Drone    measurements
y.d(:,1)   = [d0';0;0;0] + sqrt(R.e)*randn(5,1); % Initialization: Drone    measurements

Pplus.b  = diag([vari.l.x 2 vari.l.y 2]); % Initialization: Baseball state estimate covariance
Pplus.d  = diag([r.GNSS r.GNSS 0.5 r.vx r.vy r.gy]);     % Initialization: Drone    state estimate covariance
P.b(:,1) = diag(Pplus.b);                 % Initialization: Baseball state estimate covariance storage
P.d(:,1) = diag(Pplus.d);                 % Initialization: Drone    state estimate covariance storage

vk(1)                 = NaN; % Initialization: Velocity magnitude estimate
thk.r(1)              = NaN; % Initialization: Velocity angle estimate
traj(length(Xgrid),1) = NaN; % Initialization: Baseball trajectory estimate

d.f.e(:,1) = d0'; % Initialization: Drone impact avoidance location
d.f.c(:,1) = d0'; % Initialization: Drone impact avoidance location command




% Initial values of the drone state and covariance (ˆx0(+), P0(+))
Xplus.d = d.e(:,1);
% Pplus.d = diag([r,r,r,r*2,r*2,r*2]);



% Initialize timing storage arrays
tt.be = zeros(1,N-1);
tt.de = zeros(1,N-1);
tt.dr = zeros(1,N-1);
tt.dc = zeros(1,N-1);

%% Simulation

k = 0; % Discrete timestep index
j = 0; % Discrete measurement index
wait = 4; % Number of measurements to inform initial state estimate

for i = 2:length(t.c)
    fprintf('%1.0f\n',i)

    % Propagate true baseball and drone states through continous time
    b.s(:,i) = b.s(:,i-1) + dt.c*(A.bc*b.s(:,i-1) + B.bc*g + C.bc*sig.b*randn([2 1]));

    dronetrue = @(t,x) f(x,u.s(:,i-1));
    [~,xout] = ode45(dronetrue,[0 dt.c],d.s(:,i-1));
    d.s(:,i) = xout(end,:)'+ sqrt(Q.e)*randn(6,1);

    % Calculate true drone-to-baseball distance at each time step
    d2b.t(i) = sqrt((d.s(1,i)-b.s(1,i))^2 + (d.s(2,i)-b.s(3,i))^2); % UPDATE WITH ACTUAL DRONE DYNAMICS
    
    if mod(t.c(i),dt.d) == 0 % Every discrete time step:
        k = k+1;

        y.d(:,i) = h(d.s(:,i)) + sqrt(R.e)*randn(5,1); % Take drone measurements

        tic
        %%%%% Drone EKF %%%%%
        %%%%% **********************************************************************************************************************************

        A.de = Ajaco_dis(m,d.e(3,i-1),u.s(:,i-1),T); % A matrix for estimation: Current estimate and inputs
        B.de = Bjaco_dis(m,l,I,d.e(3,i-1),T);        % B matrix for estimation: Current estimate
    
        % Call EKF function
        % f is the nonlinear state equations
        % Xplus is the state
        % Pplus is the covariance
        % h is the nonlinear measurement equation
        % y is the measurement
        % Q is the covariance of the process noise
        % R is the covariance of the measurement noise
        % Ajaco is the jacobian matrix of the state equations
        % Hjaco is the jacobian matrix of the measurement equations
        [Xplus.d, Pplus.d] = ekf(h,Xplus.d,u.s(:,i-1),Pplus.d,y.d(:,i),Q.e,R.e,A.de,B.de,H.d,T);

        d.e(:,i) = Xplus.d;
        P.d(:,i) = diag(Pplus.d);

        tt.de(k) = toc;

        KZ.e{k} = circplot(d.e(1,i),d.e(2,i),R.KZ,0,0); % Estimated keepout zone coordinates

        %%%%% **********************************************************************************************************************************

        if d2b.t(i) < R.DZ                                                      % If the baseball is within the detection zone
            j = j+1;
            y.b(:,i) = H.b*b.s(:,i) + G.b*sqrt(R.b)*randn([2 1]);               % Take baseball measurement
                                               
            if j <= wait                                                        % During the waiting period:
                info(:,j) = y.b(:,i);                                           %   Collect measurement data
                Xminus.b = NaN([4 1]);                                          %   Don't make estimates yet
                Pminus.b = Pplus.b;
                
            elseif j == wait+1                                                  % At first time step after the waiting period:                                        
                Xminus.b = [mean(info(1,(end-3):end)) ; ...                     %   Base position estimates on measurements
                            mean(diff(info(1,:))/T)   ; ...                     %   Base velocity estimtaes on position measurement change
                            mean(info(2,(end-3):end)) ; ...
                            mean(diff(info(2,:))/T)]  ;

                Pminus.b = Pplus.b;                                             %   No change in covariance matrix

            else                                                                % For all times after initial estimate step:
                Xminus.b = A.bd*Xplus.b - B.bd*g;                               %   Propagate previous bb estimate through discrete dynamics (NOTE THE EXTRA TERM HERE FOR GRAVITY)
                Pminus.b = A.bd*Pplus.b*A.bd' + C.bd*vari.b*C.bd';              %   Propagate previous bb covariance through discrete dynamics; Define Q = C*var*C'
            end
            
            if j > wait

                tic
                %%%%% Baseball Kalman Filter %%%%%
                % Compute Kalman gain
                L.b = Pminus.b*H.b'/(H.b*Pminus.b*H.b' + G.b*R.b*G.b');
    
                % Measurement update equations
                Xplus.b = Xminus.b + L.b*(y.b(:,i) - H.b*Xminus.b);
                Pplus.b = (eye(4) - L.b*H.b)*Pminus.b;
            
                % State estimate & covariance storage
                b.e(:,i) = Xplus.b;
                P.b(:,i) = diag(Pplus.b);

                tt.be(k) = toc;
                
                tic
                %%%%% Routing %%%%%
                vk(i) = sqrt(Xplus.b(2)^2 + Xplus.b(4)^2);                                         % Estimated velocity magnitude
                thk.r(i) = atan(Xplus.b(4)/Xplus.b(2));                                            % Estimated velocity angle
    
                traj(:,i) = -1/2*g*(vk(i)*cos(thk.r(i)))^-2*(Xgrid-Xplus.b(1)).^2 ...
                            + tan(thk.r(i))*(Xgrid-Xplus.b(1)) + Xplus.b(3);                       % Estimated trajectory
    
                % d2p %
                d2p.e.dist(:,i) = sqrt((d.e(1,i)-Xgrid').^2 + (d.e(2,i)-traj(:,i)).^2);            % Drone-to-parabola (d2p) distance along estimated trajectory
                [d2p.e.min(i),d2p.e.minidx(i)] = min(d2p.e.dist(:,i));                             % Est. min d2p distance & index
                d2p.e.pt(:,i) = [Xgrid(d2p.e.minidx(i)) traj(d2p.e.minidx(i),i)];                  % Est. min d2p point coords
    
                % m2k %
                m2k.e.dist(:,i) = sqrt((d2p.e.pt(1,i)-KZ.e{k}.x).^2 + (d2p.e.pt(2,i)-KZ.e{k}.y).^2); % Distance between est. min d2p point and KoZ (m2k)
                [m2k.e.min(i),m2k.e.minidx(i)] = min(m2k.e.dist(:,i));                               % Est. min distance & index from min d2p point to KoZ
                % m2k.e.pt(:,i) = [cir.KZ.x(m2k.e.minidx(i)) cir.KZ.y(m2k.e.minidx(i))];             % Est. min m2k point coords
                m2k.e.pt(:,i) = [KZ.e{k}.x(m2k.e.minidx(i)) KZ.e{k}.y(m2k.e.minidx(i))];             % Est. min m2k point coords
                
                % m2m %
                m2m.e.dist(:,i) = d2p.e.pt(:,i) - m2k.e.pt(:,i);                                   % Est. min-to-min (m2m) distances (horizontal & vertical)
                
                if  d2p.e.min(i) < R.KZ                                                            % If baseball is estimated to enter keepout zone
                    d.f.e(:,i) = [d.e(1,i);d.e(2,i)] + m2m.e.dist(:,i);                            %     Update drone route from current position based on min-to-min distances
                else                                                                               % Otherwise
                    d.f.e(:,i) = d.f.e(:,i-1);                                                     %     Keep drone on same route
                end
                tt.dr(k) = toc;

            else
                b.e(:,i)   = b.e(:,i-1);
                P.b(:,i)   = P.b(:,i-1);
                vk(i)      = vk(i-1);
                thk.r(i)   = thk.r(i-1);
                traj(:,i)  = traj(:,i-1);
                d.f.e(:,i) = d.f.e(:,i-1);
            end

             if sqrt(Pminus.b(2,2)) <= 0.12 && sqrt(Pminus.b(4,4)) <= 0.12     % If drone has sufficient confidence in estimated bb trajectory
                 d.f.c(:,i) = d.f.e(:,i);                                      %    Update position command                                     
             else                                                              % Otherwise
                 d.f.c(:,i) = d.f.c(:,i-1);                                    %    Keep old command
             end

        else                                                                        % If the baseball is outside the detection zone
            y.b(:,i)   = NaN([2 1]);                                                %    No measurement
            P.b(:,i)   = P.b(:,i-1);                                                %    No covariance update
            d.f.e(:,i) = d.f.e(:,i-1);                                              %    No need to update drone routing
            d.f.c(:,i) = d.f.c(:,i-1);                                              %    No need to update drone routing command

            if j > 0                                                                %    If you have an estimate of the baseball's states
                b.e(:,i)   = A.bd*b.e(:,i-1) - B.bd*g;                              %      Continue propagating estimate through discrete dynamics
                vk(i)      = sqrt(b.e(2,i)^2 + b.e(4,i)^2);                         %      Update velocity magnitude
                thk.r(i)   = atan(b.e(4,i)/b.e(2,i));                               %      Update velocity angle
                traj(:,i) = -1/2*g*(vk(i)*cos(thk.r(i)))^-2*(Xgrid-b.e(1,i)).^2 ... %      Update est. trajectory
                            + tan(thk.r(i))*(Xgrid-b.e(1,i)) + b.e(3,i);
            else                                                                    %    Otherwise:
                b.e(:,i)   = b.e(:,i-1);                                            %      No estimate update
                vk(i)      = vk(i-1);                                               %      No velocity magnitude update
                thk.r(i)   = thk.r(i-1);                                            %      No velocity angle update
                traj(:,i)  = traj(:,i-1);                                           %      No update to estimated trajectory
                
            end
        end

        tic
        %%%%% LQR %%%%%
        A.dc = Ajaco_con(m,0,u0);  % A matrix for control: Desired states and inputs
        B.dc = Bjaco_con(m,l,I,0); % B matrix for control: Desired states
        D.d = zeros(5,2);
        
        sys.dc = ss(A.dc,B.dc,H.d,D.d);                   % Linearized state space system
        K = lqr(sys.dc,Q.c,R.c);                          % Control gain
        u.s(:,i) = u0 - K*(Xplus.d-[d.f.c(:,i);0;0;0;0]); % Control input: LQR
        % u.s(:,i) = [m*g/2;m*g/2];                       % Control input: Constant hover (test)
        tt.dc(k) = toc;

    else                           % Between discrete times
        y.b(:,i)   = y.b(:,i-1);   %    No baseball measurement update
        y.d(:,i)   = y.d(:,i-1);   %    No drone    measurement update
        b.e(:,i)   = b.e(:,i-1);   %    No baseball estimate update
        d.e(:,i)   = d.e(:,i-1);   %    No drone    estimate update
        P.b(:,i)   = P.b(:,i-1);   %    No baseball covariance update
        P.d(:,i)   = P.d(:,i-1);   %    No drone    covariance update
        vk(i)      = vk(i-1);      %    No velocity magnitude update
        thk.r(i)   = thk.r(i-1);   %    No velocity angle update
        traj(:,i)  = traj(:,i-1);  %    No update to estimated trajectory
        d.f.e(:,i) = d.f.e(:,i-1); %    No update to drone routing
        d.f.c(:,i) = d.f.c(:,i-1); %    No update to drone routing command
        u.s(:,i) = u.s(:,i-1);     %    No update to control input
    end

    t.syn(i,:) = [t.c(i) t.d(k+1)];  % Synchronize continuous and discrete times
end

%% Post-Processing

% Calculate baseball acceleration from velocity states
acc.bx = diff(b.s(2,:)*(1/dt.c));
acc.by = diff(b.s(4,:)*(1/dt.c));

% Verify process noise variance
ver.vari.bxacc = var(acc.bx);
ver.vari.byacc = var(acc.by);

% Calculate baseball deviation from disturbance-free trajectory
dev.bx = b.s(1,:)' - b.c(:,1);
dev.by = b.s(3,:)' - b.c(:,2);

% Calculate baseball measurement and estimation error
err.bm = y.b - [b.s(1,:);b.s(3,:)]; % Measurement error
err.be = b.e -  b.s;                % Estimation  error

% Calculate drone measurement and estimation error
err.dm = y.d - [d.s(1:2,:);d.s(4:6,:)]; % Measurement error
err.de = d.e - d.s;        % Estimation  error

% % Calculate true minimum-distance drone impact avoidance routing
% d.f.t(:,1) = d0'; % Initialization: Min distance avoidance position
% 
% for i = 1:length(t.c)
%     KZ.t{i} = circplot(d.s(1,i),d.s(2,i),R.KZ,0,0); % True keepout zone coordinates
% 
%     %%%%% d2p %%%%%
%     d2p.t.dist(:,i) = sqrt((d.s(1,:)-b.s(1,:)).^2 + (d.s(2,:)-b.s(3,:)).^2); % Drone-to-parabola (d2p) distance along true trajectory
%     [d2p.t.min(i),d2p.t.minidx(i)] = min(d2p.t.dist(:,i));                   % True min d2p distance & index
%     d2p.t.pt(:,i) = [b.s(1,d2p.t.minidx(i)) b.s(3,d2p.t.minidx(i))];         % True min d2p point coords
% 
%     %%%%% m2k %%%%%
%     m2k.t.dist(:,i) = sqrt((d2p.t.pt(1,i)-KZ.t{i}.x).^2 + (d2p.t.pt(2,i)-KZ.t{i}.y).^2); % Distance between true min d2p point and KoZ (m2k)
%     [m2k.t.min(i),m2k.t.minidx(i)] = min(m2k.t.dist(:,i));                               % True min distance & index from min d2p point to KoZ
%     m2k.t.pt(:,i) = [KZ.t{i}.x(m2k.t.minidx(i)) KZ.t{i}.y(m2k.t.minidx(i))];             % True min m2k point coords
% 
%     %%%%% m2m %%%%%
%     m2m.t.dist(:,i) = d2p.t.pt(:,i) - m2k.t.pt(:,i); % True min-to-min (m2m) distances (horizontal & vertical)
% 
%     if  d2p.t.min(i) < R.KZ                          % If baseball is estimated to enter keepout zone
%         d.f.t(:,i+1) = d.s(1:2,i) + m2m.t.dist(:,i); %     Update drone route from current position based on min-to-min distances
%     else
%         d.f.t(:,i+1) = d.f.t(:,i);
%     end
% end

%%%%% Calculate true minimum-distance drone impact avoidance routing %%%%%
% d.f.t(:,1) = d0'; % Initialization: Min distance avoidance position

% for i = 1:length(t.c)
KZ.t0 = circplot(d.s(1,1),d.s(2,1),R.KZ,0,0);                           % True keepout zone coordinates

% d2p %
d2p.t.dist = sqrt((d.s(1,1)-b.s(1,:)).^2 + (d.s(2,1)-b.s(3,:)).^2);     % Drone-to-parabola (d2p) distance along true trajectory
[d2p.t.min,d2p.t.minidx] = min(d2p.t.dist);                             % True min d2p distance & index
d2p.t.pt = [b.s(1,d2p.t.minidx) b.s(3,d2p.t.minidx)];                   % True min d2p point coords

% m2k %
m2k.t.dist = sqrt((d2p.t.pt(1)-KZ.t0.x).^2 + (d2p.t.pt(2)-KZ.t0.y).^2); % Distance between true min d2p point and KoZ (m2k)
[m2k.t.min,m2k.t.minidx] = min(m2k.t.dist);                             % True min distance & index from min d2p point to KoZ
m2k.t.pt = [KZ.t0.x(m2k.t.minidx) KZ.t0.y(m2k.t.minidx)];               % True min m2k point coords

% m2m %
m2m.t.dist = d2p.t.pt - m2k.t.pt;                                       % True min-to-min (m2m) distances (horizontal & vertical)

d.f.t = d.s(1:2,1) + m2m.t.dist;                                        % Update drone route from current position based on min-to-min distances

% Calculate estimated drone-to-baseball distance
d2b.e = sqrt((d.e(1,:)-b.e(1,:)).^2 + (d.e(2,:)-b.e(3,:)).^2);          

% Calculate true velocity magnitude and angle
vt = sqrt(b.s(2,:).^2 + b.s(4,:).^2);
tht.r = atan(b.s(4,:)./b.s(2,:));

% Inferred Velocity from Position Measurements
inf.vx = diff(y.b(1,(1:dt.d/dt.c:end)))/T;
inf.vy = diff(y.b(2,(1:dt.d/dt.c:end)))/T;

%% Plotting

%%%%% Baseball time domain %%%%%
figure('Name','Traj t','NumberTitle','off')
subplot(2,1,1)
plot(t.c,b.c(:,1),'b-', 'LineWidth',4);                   hold on
plot(t.c,b.g(:,1),'r-.','LineWidth',2);                   hold on
plot(t.d,b.n(:,1),'c*', 'LineWidth',0.75,'MarkerSize',5); grid on
title('Baseball Horizontal Time History')
xlabel('Time [s]')
ylabel('Horizontal Position [m]')
legend('Dynamics','Geometry','Noisey')

subplot(2,1,2)
plot(t.c,b.c(:,2),'b-', 'LineWidth',4);                   hold on
plot(t.c,b.g(:,2),'r-.','LineWidth',2);                   hold on
plot(t.d,b.n(:,2),'c*', 'LineWidth',0.75,'MarkerSize',5); hold on
yline(0,          'k-', 'LineWidth',1);                   grid on
title('Baseball Vertical Time History')
xlabel('Time [s]')
ylabel('Vertical Position [m]')
legend('Dynamics','Geometry','Noisey')

%%%%% Baseball state space %%%%%
figure('Name','Traj x','NumberTitle','off')
plot(b.c(:,1),b.c(:,2),'b-', 'LineWidth',5);                    hold on
plot(b.g(:,1),b.g(:,2),'r-.','LineWidth',3);                    hold on
plot(b.s(1,:),b.s(3,:),'g-', 'LineWidth',1.5);                  hold on
plot(b.n(:,1),b.n(:,2),'c*', 'LineWidth',0.75,'MarkerSize',5);  hold on
plot(BCs(:,1),BCs(:,2),'rx', 'LineWidth',2,   'MarkerSize',10); hold on
yline(0,'k-','LineWidth',1);                                    grid on
title('Baseball Trajectory')
xlabel('Horizontal Position [m]')
ylabel('Vertical Position [m]')
legend('Dynamics','Geometry','Simulation','Noisey')

%%%%% Baseball trajectory and drone (Initial) %%%%%
figure('Name','B & D 0','NumberTitle','off')
plot(b.c(:,1),b.c(:,2),'k--', 'LineWidth',1);                                                     hold on
plot(d0(1),d0(2),'o', 'MarkerSize',10,'MarkerFaceColor','#8000ff','MarkerEdgeColor','#8000ff');   hold on
plot([m2k.pt(1) d2p.pt(1)],[m2k.pt(2) d2p.pt(2)],'ro','MarkerSize',2,'MarkerFaceColor','r');      hold on
circplot(d0(1),d0(2),R.DZ,                                                          '#ff8000',1); hold on
circplot(d0(1),d0(2),R.KZ,                                                          '#ff0000',1); hold on
plot([d0(1) df(1)],[d0(2) df(2)],'m-.x','LineWidth',1,'MarkerSize',5);                            grid on
title('Baseball Trajectory and Drone (Initial)')
xlabel('Horizontal Position [m]'); xlim([-10 10])
ylabel('Vertical Position [m]');   ylim([0 20])
legend('Baseball Trajectory','Drone','','Detection Zone','Keepout Zone','Avoidance Route')

%%%%% Baseball trajectory and drone (Final) %%%%%
figure('Name','B & D f','NumberTitle','off')
plot(b.c(:,1),b.c(:,2),'k--', 'LineWidth',1);                                                     hold on
plot(df(1),df(2),'o', 'MarkerSize',10,'MarkerFaceColor','#8000ff','MarkerEdgeColor','#8000ff');   hold on
plot([m2k.pt(1) d2p.pt(1)],[m2k.pt(2) d2p.pt(2)],'ro','MarkerSize',2,'MarkerFaceColor','r');      hold on
circplot(df(1),df(2),R.DZ,                                                          '#ff8000',1); hold on
circplot(df(1),df(2),R.KZ,                                                          '#ff0000',1); hold on
plot([d0(1) df(1)],[d0(2) df(2)],'m-.x','LineWidth',1,'MarkerSize',5);                            grid on
title('Baseball Trajectory and Drone (Final)')
xlabel('Horizontal Position [m]'); xlim([-10 10])
ylabel('Vertical Position [m]');   ylim([0 20])
legend('Baseball Trajectory','Drone','','Detection Zone','Keepout Zone','Avoidance Route')

%%%%% Calculated Point-to-Point Distances %%%%%
figure('Name','Dist','NumberTitle','off')

subplot(2,1,1)
plot(b.c(:,1),d2p.dist,      'b-','LineWidth',2);                 hold on
plot(b.c(d2p.minidx),d2p.min,'rx','LineWidth',2,'MarkerSize',10); grid on
title('Drone-to-Parabola Distance')
xlabel('Horizontal Position [m]'); ylabel('Distance [m]')
legend('Distance','Min')

subplot(2,1,2)
plot(cir.KZ.x,m2k.dist,                        'b-','LineWidth',2);                  hold on
plot(cir.KZ.x(m2k.minidx),m2k.dist(m2k.minidx),'rx','LineWidth',2,'MarkerSize',10) ; grid on
title('Min Drone-to-Parabola Point to Keepout Zone Distance')
xlabel('Horizontal Position [m]'); ylabel('Distance [m]')
legend('Distance','Min')

%%%%% Time %%%%%
figure('Name','tsyn','NumberTitle','off')
plot(t.syn(:,1),t.syn(:,2),'b-'); grid on
title('Discrete vs Continuous Time')
xlabel('Continuous Time [s]'); ylabel('Discrete Time [s]')

%%%%% Noise %%%%%
figure('Name','Noise','NumberTitle','off')

subplot(2,1,1)
plot(t.d,noise.x,'bo','MarkerSize',5); hold on
plot(t.d,noise.y,'rx','MarkerSize',5); grid on
title('Baseball Position Noise Time Histories')
legend('Horizontal','Vertical')

subplot(2,1,2)
histogram(noise.x,100); hold on
histogram(noise.y,200); grid on
title('Baseball Position Noise Histograms')
legend('Horizontal','Vertical')

%%%%% Process Noise %%%%%
% figure('Name','w','NumberTitle','off')
% 
% subplot(2,1,1)
% plot(t.c(2:end),acc.bx,'bo','MarkerSize',1); hold on
% plot(t.c(2:end),acc.by,'ro','MarkerSize',1); grid on
% title('Baseball Acceleration Subject to Process Noise')
% legend('Horizontal','Vertical')
% ylabel('Acceleration [m/s^2]')
% 
% subplot(2,1,2)
% plot(t.c,dev.bx,'b-','LineWidth',2); hold on
% plot(t.c,dev.by,'r-','LineWidth',2); grid on
% title('Baseball Deviation from Disturbance-Free Trajectory')
% legend('Horizontal','Vertical')
% ylabel('Deviation [m]')
% xlabel('Time [s]')

%%%%% Simulation xy: Initial %%%%%
figure('Name','Sim xy t0','NumberTitle','off')
plot(d.s(1,1),d.s(2,1),'o', 'MarkerSize',10,'MarkerFaceColor','#8000ff','MarkerEdgeColor','#8000ff');   hold on
circplot(d.s(1,1),d.s(2,1),R.DZ,                                                          '#ff8000',1); hold on
circplot(d.s(1,1),d.s(2,1),R.KZ,                                                          '#ff0000',1); hold on
plot(b.s(1,:),b.s(3,:),                      'k-.','LineWidth',1);                                      hold on
plot(y.b(1,:),y.b(2,:),                      'bx', 'LineWidth',1,'MarkerSize',3);                       hold on
plot(b.e(1,:),b.e(3,:),                      'g-', 'LineWidth',1);                                      hold on
plot(Xgrid,traj(:,end),                      'c-', 'LineWidth',1);                                      hold on
plot([d.s(1,1) d.f.t(1)],[d.s(2,1) d.f.t(2)],'-.*','LineWidth',1,'MarkerSize',7,'Color','#ff0080');     hold on
% plot(d.f.c(1,:),d.f.c(2,:),                'm:x','LineWidth',1,'MarkerSize',2);                       grid on
plot(d.s(1,:),d.s(2,:),                      'm-.','LineWidth',1);                                      grid on
title('Simulation Results (Drone at Initial State)')
xlabel('Horizontal Position [m]'); ylabel('Vertical Position [m]')
legend('Drone at t_0','Detection Boundary','Keepout Boundary',...
       'BB: True Trajectory','BB: Measurements','BB: Estimate','BB: Traj Est at t_f', ...
       'Min Dist Route','Executed Route')
% xlim([d.s(1,1)-R.DZ d.s(1,1)+R.DZ])
% ylim([0             d.s(2,1)+R.DZ])
xlim([-6 6]); ylim([0 12])

%%%%% Simulation xy: Final %%%%%
figure('Name','Sim xy tf','NumberTitle','off')
plot(d.s(1,end),d.s(2,end),'o', 'MarkerSize',10,'MarkerFaceColor','#8000ff','MarkerEdgeColor','#8000ff');   hold on
circplot(d.s(1,end),d.s(2,end),R.DZ,                                                          '#ff8000',1); hold on
circplot(d.s(1,end),d.s(2,end),R.KZ,                                                          '#ff0000',1); hold on
plot(b.s(1,:),b.s(3,:),                      'k-.','LineWidth',1);                                          hold on
plot(y.b(1,:),y.b(2,:),                      'bx', 'LineWidth',1,'MarkerSize',3);                           hold on
plot(b.e(1,:),b.e(3,:),                      'g-', 'LineWidth',1);                                          hold on
plot(Xgrid,traj(:,end),                      'c-', 'LineWidth',1);                                          hold on
plot([d.s(1,1) d.f.t(1)],[d.s(2,1) d.f.t(2)],'-.*','LineWidth',1,'MarkerSize',7,'Color','#ff0080');         hold on
% plot(d.f.c(1,:),d.f.c(2,:),                'm:x','LineWidth',1,'MarkerSize',2);                           grid on
plot(d.s(1,:),d.s(2,:),                      'm-.','LineWidth',1);                                          grid on
title('Simulation Results (Drone at Final State)')
xlabel('Horizontal Position [m]'); ylabel('Vertical Position [m]')
legend('Drone at t_f','Detection Boundary','Keepout Boundary',...
       'BB: True Trajectory','BB: Measurements','BB: Estimate','BB: Traj Est at t_f', ...
       'Min Dist Route','Executed Route')
% xlim([d.s(1,1)-R.DZ d.s(1,1)+R.DZ])
% ylim([0             d.s(2,1)+R.DZ])
xlim([-6 6]); ylim([0 12])

%%%%% Simulation (Position in Time Domain) %%%%%
figure('Name','Ba p(t)','NumberTitle','off')

subplot(2,1,1)
plot(t.c,b.s(1,:),'k-.','LineWidth',1,'MarkerSize',5); hold on
plot(t.c,y.b(1,:),'b-', 'LineWidth',1,'MarkerSize',5); hold on
plot(t.c,b.e(1,:),'g-', 'LineWidth',1,'MarkerSize',5); grid on
title('Baseball Horizontal Trajectory')
ylabel('Horizontal Position [m]')
legend('True','Measurements','Estimate','Location','southeast')

subplot(2,1,2)
plot(t.c,b.s(3,:),'k-.','LineWidth',1,'MarkerSize',5); hold on
plot(t.c,y.b(2,:),'b-', 'LineWidth',1,'MarkerSize',5); hold on
plot(t.c,b.e(3,:),'g-', 'LineWidth',1,'MarkerSize',5); grid on
title('Baseball Vertical Trajectory')
ylabel('Vertical Position [m]')
legend('True','Measurements','Estimate')
xlabel('Time [s]')

%%%%% Simulation (Velocity in Time Domain) %%%%%
figure('Name','Ba v(t)','NumberTitle','off')

subplot(2,1,1)
plot(t.c,b.s(2,:),'k-.','LineWidth',1,'MarkerSize',5); hold on
plot(t.c,b.e(2,:),'g-', 'LineWidth',1,'MarkerSize',5); grid on
title('Baseball Horizontal Velocity')
ylabel('Horizontal Velocity [m/s]')
legend('True','Estimate','Location','southeast')

subplot(2,1,2)
plot(t.c,b.s(4,:),'k-.','LineWidth',1,'MarkerSize',5); hold on
plot(t.c,b.e(4,:),'g-', 'LineWidth',1,'MarkerSize',5); grid on
title('Baseball Vertical Velocity')
ylabel('Vertical Velocity [m/s]')
legend('True','Estimate')
xlabel('Time [s]')

%%%%% Distance from Drone %%%%%
figure('Name','d2b','NumberTitle','off')
plot(t.c,d2b.t,'b-', 'LineWidth',2);                   hold on
plot(t.c,d2b.e,'g-', 'LineWidth',1.5);                 hold on
yline(R.DZ,    '-.', 'LineWidth',2,'Color','#ff8000'); hold on
yline(R.KZ,    'r-.','LineWidth',2);                   grid on
title('Drone-to-Baseball Distance')
xlabel('Time [s]'); ylabel('Distance [m]')
legend('True Distance','Estimated Distance','Detection Boundary','Keepout Boundary')
ylim([0 max(d2b.t)])

%%%%% Error: Baseball Position %%%%%
figure('Name','Err bp','NumberTitle','off')

subplot(2,1,1)
yline(0,                   'k-', 'LineWidth',1); hold on
plot(t.c,err.bm(1,:),      'b-', 'LineWidth',1); hold on
plot(t.c,err.be(1,:),      'g-', 'LineWidth',1); hold on
plot(t.c, 3*sqrt(P.b(1,:)),'r-.','LineWidth',1); hold on
plot(t.c,-3*sqrt(P.b(1,:)),'r-.','LineWidth',1); grid on
title('Error: Baseball Horizontal Position')
legend('','Measurement','Estimate','3\sigma')
ylabel('Error [m]')

subplot(2,1,2)
yline(0,                   'k-', 'LineWidth',1); hold on
plot(t.c,err.bm(2,:),      'b-', 'LineWidth',1); hold on
plot(t.c,err.be(3,:),      'g-', 'LineWidth',1); hold on
plot(t.c, 3*sqrt(P.b(3,:)),'r-.','LineWidth',1); hold on
plot(t.c,-3*sqrt(P.b(3,:)),'r-.','LineWidth',1); grid on
title('Error: Baseball Vertical Position')
legend('','Measurement','Estimate','3\sigma')
ylabel('Error [m]')
xlabel('Time [s]')

%%%%% Error: Baseball Velocity %%%%%
figure('Name','Err bv','NumberTitle','off')

subplot(2,1,1)
yline(0,                   'k-', 'LineWidth',1); hold on
plot(t.c,err.be(2,:),      'g-', 'LineWidth',1); hold on
plot(t.c, 3*sqrt(P.b(2,:)),'r-.','LineWidth',1); hold on
plot(t.c,-3*sqrt(P.b(2,:)),'r-.','LineWidth',1); grid on
title('Error: Baseball Horizontal Velocity')
legend('','Estimate','3\sigma')
ylabel('Error [m/s]')

subplot(2,1,2)
yline(0,                   'k-', 'LineWidth',1); hold on
plot(t.c,err.be(4,:),      'g-', 'LineWidth',1); hold on
plot(t.c, 3*sqrt(P.b(4,:)),'r-.','LineWidth',1); hold on
plot(t.c,-3*sqrt(P.b(4,:)),'r-.','LineWidth',1); grid on
title('Error: Baseball Vertical Velocity')
legend('','Estimate','3\sigma')
ylabel('Error [m/s]')
xlabel('Time [s]')

% %%%%% Percent Error %%%%%
% figure('Name','%Err','NumberTitle','off')
% 
% 
% %%%%% MSE Error: Trajectory %%%%%
% figure('Name','Err Tr','NumberTitle','off')
% % MSE error b/w actual trajectory and true?

%%%%% Standard Deviation %%%%%
figure('Name','Std Dev','NumberTitle','off')

subplot(2,1,1)
plot(t.c,sqrt(P.b(1,:)),'b-','LineWidth',2); hold on
plot(t.c,sqrt(P.b(3,:)),'r-','LineWidth',1); grid on
title('Baseball Position Estimate Std. Dev.')
legend('Vertical','Horizontal')

subplot(2,1,2)
plot(t.c,sqrt(P.b(2,:)),'c-','LineWidth',2); hold on
plot(t.c,sqrt(P.b(4,:)),'m-','LineWidth',1); grid on
title('Baseball Velocity Estimate Std. Dev.')
legend('Vertical','Horizontal')
xlabel('Time [s]')

%%%%% Trajectory Parameters %%%%%
figure('Name','Est Traj 1','NumberTitle','off')

subplot(2,1,1)
plot(t.c,vt,'b-','LineWidth',1); hold on
plot(t.c,vk,'g-','LineWidth',1); grid on
title('Baseball Velocity Magnitude')
legend('True','Estimated')
ylabel('Velocity [m/s]')

subplot(2,1,2)
plot(t.c,tht.r*180/pi,'b-','LineWidth',1); hold on
plot(t.c,thk.r*180/pi,'g-','LineWidth',1); grid on
title('Baseball Velocity Angle')
legend('True','Estimated')
ylabel('Angle [deg]')
xlabel('Time [s]')

%%%%% Estimated Trajectories %%%%%
figure('Name','Est Traj 2','NumberTitle','off')
plot(b.s(1,:),b.s(3,:),'b-','LineWidth',5); hold on

for j = 1:dt.d/dt.c:length(t.c)
    plot(Xgrid,traj(:,j),'c:','LineWidth',0.05); hold on
end
plot(d2p.e.pt(1,:),d2p.e.pt(2,:),'rx',  'LineWidth',1,'MarkerSize',3); hold on
% plot(m2k.e.pt(1,:),m2k.e.pt(2,:),'cx',  'LineWidth',1,'MarkerSize',3); hold on
% plot(d.f.e(1,:),   d.f.e(2,:), 'm-.x','LineWidth',1,'MarkerSize',3); hold on
grid on
title('True and Estimated Baseball Trajectories')
xlabel('Horizontal Position [m]')
ylabel('Vertical Position [m]')
legend('True','Estimated')
xlim([b.s(1,1) ceil(b.s(1,end))])
ylim([0 ceil(max(d.f.e(2,:)))])

%%%%% Drone Routing %%%%%
figure('Name','Route','NumberTitle','off')

subplot(2,1,1)
yline(d.f.t(1),'k-.','LineWidth',1,'Color','#ff0080'); hold on
% plot(t.c,d.f.t(1,:),'k-.','LineWidth',1); hold on
plot(t.c,d.f.e(1,:),'m-', 'LineWidth',1); hold on
plot(t.c,d.f.c(1,:),'b-.','LineWidth',1); grid on
title('Drone Impact Avoidance Routing: Horizontal Position')
ylabel('Horizontal Position [m]')
legend('Min Distance','Via Estimation','Command')

subplot(2,1,2)
yline(d.f.t(2),'k-.','LineWidth',1,'Color','#ff0080'); hold on
% plot(t.c,d.f.t(2,:),'k-.','LineWidth',1); hold on
plot(t.c,d.f.e(2,:),'m-', 'LineWidth',1); hold on
plot(t.c,d.f.c(2,:),'b-.','LineWidth',1); grid on
title('Drone Impact Avoidance Routing: Vertical Position')
ylabel('Vertical Position [m]')
legend('Min Distance','Via Estimation','Command')
xlabel('Time [s]')

%%%%% Input Time Histories %%%%%
figure('Name','Inputs','NumberTitle','off')
plot(t.c,u.s(1,:),'b-', 'LineWidth',1); hold on
plot(t.c,u.s(2,:),'r-', 'LineWidth',1); hold on
yline(m*g/2,      'k-.','LineWidth',1); grid on
title('Propulsor Inputs')
xlabel('Time [s]'); ylabel('Thrust [N]')
legend('Left','Right','mg/2')

%%%%% State Time Histories: Position %%%%%
figure('Name','Dr p(t)','NumberTitle','off')

subplot(3,1,1)
plot(t.c,d.f.c(1,:),               'k-.','LineWidth',1); hold on
plot(t.c,d.s(1,:),                 'b-', 'LineWidth',2); hold on
plot(t.c,d.e(1,:),                 'g-.','LineWidth',2); hold on
plot(t.c,y.d(1,:),                 'ro', 'LineWidth',1,'MarkerSize',1); hold on
plot(t.c,d.s(1,:)+3*sqrt(P.d(1,:)),'m-.','LineWidth',1); hold on
plot(t.c,d.s(1,:)-3*sqrt(P.d(1,:)),'m-.','LineWidth',1); grid on
title('Drone Horizontal Position')
ylabel('Position [m]');
legend('Reference','State','Estimate','Measurements','3\sigma')
ylim([-0.2 0.6])

subplot(3,1,2)
plot(t.c,d.f.c(2,:),               'k-.','LineWidth',1); hold on
plot(t.c,d.s(2,:),                 'b-', 'LineWidth',2); hold on
plot(t.c,d.e(2,:),                 'g-.','LineWidth',2); hold on
plot(t.c,y.d(2,:),                 'ro', 'LineWidth',1,'MarkerSize',1); hold on
plot(t.c,d.s(2,:)+3*sqrt(P.d(2,:)),'m-.','LineWidth',1); hold on
plot(t.c,d.s(2,:)-3*sqrt(P.d(2,:)),'m-.','LineWidth',1); grid on
title('Drone Vertical Position')
ylabel('Position [m]');
legend('Reference','State','Estimate','Measurements','3\sigma')
ylim([9.8 12.2])

subplot(3,1,3)
yline(0,                           'k-.','LineWidth',1); hold on
plot(t.c,d.s(3,:),                 'b-', 'LineWidth',2); hold on
plot(t.c,d.e(3,:),                 'g-.','LineWidth',2); hold on
plot(t.c,d.s(3,:)+3*sqrt(P.d(3,:)),'m-.','LineWidth',1); hold on
plot(t.c,d.s(3,:)-3*sqrt(P.d(3,:)),'m-.','LineWidth',1); grid on
title('Drone Angular Position')
ylabel('Angle [rad]');
legend('Reference','State','Estimate','3\sigma')
xlabel('Time [s]')
ylim([-0.2 0.2])

%%%%% State Time Histories: Velocity %%%%%
figure('Name','Dr v(t)','NumberTitle','off')

subplot(3,1,1)
yline(0,                           'k-.','LineWidth',1); hold on
plot(t.c,d.s(4,:),                 'b-', 'LineWidth',2); hold on
plot(t.c,y.d(3,:),                 'r-', 'LineWidth',1); hold on
plot(t.c,d.e(4,:),                 'g-.','LineWidth',2); hold on
plot(t.c,d.s(4,:)+3*sqrt(P.d(4,:)),'m-.','LineWidth',1); hold on
plot(t.c,d.s(4,:)-3*sqrt(P.d(4,:)),'m-.','LineWidth',1); grid on
title('Drone Horizontal Velocity')
ylabel('Velocity [m/s]');
legend('Reference','State','Estimate','Measurements','3\sigma')

subplot(3,1,2)
yline(0,                           'k-.','LineWidth',1); hold on
plot(t.c,d.s(5,:),                 'b-', 'LineWidth',2); hold on
plot(t.c,d.e(5,:),                 'g-.','LineWidth',2); hold on
plot(t.c,y.d(4,:),                 'r-', 'LineWidth',1); hold on
plot(t.c,d.s(5,:)+3*sqrt(P.d(5,:)),'m-.','LineWidth',1); hold on
plot(t.c,d.s(5,:)-3*sqrt(P.d(5,:)),'m-.','LineWidth',1); grid on
title('Drone Vertical Velocity')
ylabel('Velocity [m/s]');
legend('Reference','State','Estimate','Measurements','3\sigma')

subplot(3,1,3)
yline(0,                           'k-.','LineWidth',1); hold on
plot(t.c,d.s(6,:),                 'b-', 'LineWidth',2); hold on
plot(t.c,d.e(6,:),                 'g-.','LineWidth',2); hold on
plot(t.c,y.d(5,:),                 'r-', 'LineWidth',1); hold on
plot(t.c,d.s(6,:)+3*sqrt(P.d(5,:)),'m-.','LineWidth',1); hold on
plot(t.c,d.s(6,:)-3*sqrt(P.d(5,:)),'m-.','LineWidth',1); grid on
title('Drone Angular Velocity')
ylabel('Angular Velocity [rad/s]')
legend('Reference','State','Estimate','Measurements','3\sigma')
xlabel('Time [s]')

%%%%% Drone Position %%%%%
figure('Name','Drone xy','NumberTitle','off')
plot(d.s(1,:),d.s(2,:),'k-.', 'LineWidth',0.5,'MarkerSize',1);  hold on
plot(y.d(1,:),y.d(2,:),'bx',  'LineWidth',1,  'MarkerSize',5);  grid on
plot(d.e(1,:),d.e(2,:),'g-.x','LineWidth',0.5,'MarkerSize',5);  hold on
plot(d0(1),d0(2),      'rx',  'LineWidth',2,  'MarkerSize',10); grid on
xlabel('Horizontal Position [m]')
ylabel('Vertical Position [m]')
title('Drone Position')
legend('True','Measurements','Estimate','Initial')

%%%%% Error: Drone Position %%%%%

figure('Name','Err: Dr p','NumberTitle','off')

subplot(3,1,1)
yline(0,                   'k-', 'LineWidth',1); hold on
plot(t.c,err.dm(1,:),      'b-', 'LineWidth',1); hold on
plot(t.c,err.de(1,:),      'g-', 'LineWidth',1); hold on
plot(t.c, 3*sqrt(P.d(1,:)),'m-.','LineWidth',1); hold on
plot(t.c,-3*sqrt(P.d(1,:)),'m-.','LineWidth',1); grid on
title('Error: Drone Horizontal Position')
xlabel('Time [s]'); ylabel('Error [m]')
legend('','Measurement','Estimate','3\sigma')

subplot(3,1,2)
yline(0,                   'k-', 'LineWidth',1); hold on
plot(t.c,err.dm(2,:),      'b-', 'LineWidth',1); hold on
plot(t.c,err.de(2,:),      'g-', 'LineWidth',1); hold on
plot(t.c, 3*sqrt(P.d(2,:)),'m-.','LineWidth',1); hold on
plot(t.c,-3*sqrt(P.d(2,:)),'m-.','LineWidth',1); grid on
title('Error: Drone Vertical Position')
xlabel('Time [s]'); ylabel('Error [m]')
legend('','Measurement','Estimate','3\sigma')

subplot(3,1,3)
yline(0,                   'k-', 'LineWidth',1); hold on
% plot(t.c,err.dm(3,:),      'b-', 'LineWidth',1); hold on
plot(t.c,err.de(3,:),      'g-', 'LineWidth',1); hold on
plot(t.c, 3*sqrt(P.d(3,:)),'m-.','LineWidth',1); hold on
plot(t.c,-3*sqrt(P.d(3,:)),'m-.','LineWidth',1); grid on
title('Error: Drone Angular Position')
xlabel('Time [s]'); ylabel('Error [rad]')
legend('','Estimate','3\sigma')

%%%%% Error: Drone Velocity %%%%%

figure('Name','Err: Dr v','NumberTitle','off')

subplot(3,1,1)
yline(0,                   'k-', 'LineWidth',1); hold on
plot(t.c,err.dm(3,:),      'b-', 'LineWidth',1); hold on
plot(t.c,err.de(4,:),      'g-', 'LineWidth',1); hold on
plot(t.c, 3*sqrt(P.d(4,:)),'m-.','LineWidth',1); hold on
plot(t.c,-3*sqrt(P.d(4,:)),'m-.','LineWidth',1); grid on
title('Error: Drone Horizontal Velocity')
xlabel('Time [s]'); ylabel('Error [m/s]')
legend('','Measurement','Estimate','3\sigma')

subplot(3,1,2)
yline(0,                   'k-', 'LineWidth',1); hold on
plot(t.c,err.dm(4,:),      'b-', 'LineWidth',1); hold on
plot(t.c,err.de(5,:),      'g-', 'LineWidth',1); hold on
plot(t.c, 3*sqrt(P.d(5,:)),'m-.','LineWidth',1); hold on
plot(t.c,-3*sqrt(P.d(5,:)),'m-.','LineWidth',1); grid on
title('Error: Drone Vertical Velocity')
xlabel('Time [s]'); ylabel('Error [m/s]')
legend('','Measurement','Estimate','3\sigma')

subplot(3,1,3)
yline(0,                   'k-', 'LineWidth',1); hold on
plot(t.c,err.dm(5,:),      'b-', 'LineWidth',1); hold on
plot(t.c,err.de(6,:),      'g-', 'LineWidth',1); hold on
plot(t.c, 3*sqrt(P.d(6,:)),'m-.','LineWidth',1); hold on
plot(t.c,-3*sqrt(P.d(6,:)),'m-.','LineWidth',1); grid on
title('Error: Drone Angular Velocity')
xlabel('Time [s]'); ylabel('Error [rad/s]')
legend('','Measurement','Estimate','3\sigma')

%% Plot Timing

tt.stack = [tt.be;tt.de;tt.dr;tt.dc];

figure('Name','Time','NumberTitle','off')
area(tt.stack');              hold on
yline(T,'k--','LineWidth',1); grid on
title('Computational Time at each Discrete Step (Stacked)')
xlabel('Discrete Step [#]'); ylabel('Time [s]')
legend('Baseball: Estimation','Drone: Estimation','Drone: Routing','Drone: Control','Time Step')
ylim([0 0.011])

%% Helper Functions

function circ_coords = circplot(x,y,r,colstr,plot_tog)
    th_div = 500; % # of angle increments in circles
    th = (0:2*pi/th_div:2*pi)';
    xunit = r * cos(th) + x;
    yunit = r * sin(th) + y;
    % circ_coords = [xunit yunit];
    circ_coords.x = xunit;
    circ_coords.y = yunit;
    if plot_tog == 1
        plot(xunit,yunit,'-.','Color',colstr);
    else
    end
end

% Extended Kalman Filter: Estimate Xplus and Pplus
function [Xplus, Pplus] = ekf(h,Xplus,u,Pplus,y,Q,R,A,B,H,T)

g = 9.81;
G = eye(5);

%%%%% Propagation %%%%%
Xminus = A*Xplus + B*u - [0;0;0;0;g*T;0]; % Propagated state
Pminus = A*Pplus*A' + Q;                  % Propagated covariance

hx = h(Xminus); % Predicted measurement

L = Pminus*H'/(H*Pminus*H' + G*R*G'); % Kalman gain

%%%%% Measurement Update %%%%%
Xplus = Xminus + L*(y - hx); % Updated state
Pplus = Pminus - L*H*Pminus; % Updated covariance

end