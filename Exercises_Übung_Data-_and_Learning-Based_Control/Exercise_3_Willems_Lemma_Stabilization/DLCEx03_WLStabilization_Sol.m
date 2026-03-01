% ---------------------------------------------------------------------
%
% DLC exercise on using Willems' Lemma for data-based control design
%
% Required packages:
%   yalmip: add to path
%   sedumi: add to path and run command "install_sedumi"
%
% Based on the examples in
%   [1] De Persis, C. & Tesi, P.: Formulas for Data-Driven Control:
%       Stabilization, Optimality, and Robustness
%       IEEE Transactions on Automatic Control, 2020, 65, 909-924.
%   [2] Walsh, G. & Ye, H.: Scheduling of networked control systems
%       IEEE Control Systems Magazine, 2001, 21, 57-65.
%
% ---------------------------------------------------------------------
%
% Main function
%
%   DLCEx03_WLStabilization_Sol (Q,R)
%
%       Q: Weighting matrix for x in the LQR problem, default 0
%       R: Weighting matrix for u in the LQR problem, default 0
%
%   When R is zero, a stabilizing controller is computed.
%   Otherwise, the LQR controller is computed.
%
% ---------------------------------------------------------------------
%
% (c) 2025 Torsten Lilge & Mingzhou Yin, Institut für Regelungstechnik
%                                        Leibniz Univerität Hannover
%
% ---------------------------------------------------------------------

function DLCEx03_WLStabilization_Sol (varargin)
  
  % -------------------------------------------------------------------
  % General definitions
  % -------------------------------------------------------------------

  % -------------------------------------------------------------------
  % Check the system Matlab/Octave
  if exist ('OCTAVE_HOME','builtin') == 5
    pkg load control;         % Load the control package if we're on Octave
  end


  % -------------------------------------------------------------------
  % Collect data and build Hankel matrices
  % -------------------------------------------------------------------
  rng (4,'twister');          % Set the random number generator
  [u_t,x_t] = batch_data ();  % Data collection

  % Get system and data dimensions
  N = size (u_t,1) - 1;       % u_t/x_t has a length of (N+1)
  m = size (u_t,2);           % Number of inputs
  n = size (x_t,2);           % Number of states

  % Define Hankel matrices
  Hu  = H (1, u_t(1:N,:));    % H_1(u[0,N-1])
  Hx  = H (1, x_t(1:N,:));    % H_1(x[0,N-1])
  Hxp = H (1, x_t(2:N+1,:));  % H_1(x[1,N])

  % Test for persistently exciting input of order (n+1)
  H_PE = H (n+1, u_t(1:N,:));
  if rank (H_PE) < m*(n+1)
    error ('u_t is not persistently exciting');
  end


  % -------------------------------------------------------------------
  % Parameters
  % -------------------------------------------------------------------

  % -------------------------------------------------------------------
  % Arguments from the user
  Q = zeros (n,n);        % Default Q = 0
  R = zeros (m,m);        % Default R = 0
  if nargin > 0
    Q = varargin{1};
    if nargin > 1
      R = varargin{2};
      if nargin > 2
        warning ('Only 2 arguments Q and R expected, ignoring the rest');
      end
    else
      error ('Found only Q, still missing R');
    end
  end

  % -------------------------------------------------------------------
  % Check Q and R for correct sizes
  if (size (Q,1) ~= n) || (size (Q,2) ~=n)
    error ('Q must be a %d x %d matrix', n, n);
  end
  if (size (R,1) ~= m) || (size (R,2) ~=m)
    error ('R must be a %d x %d matrix', m, m);
  end
  
  
  % -------------------------------------------------------------------
  % Setup the solver
  sdpopt = sdpsettings('solver','sedumi','verbose',0,'debug',0,'warning',1);


  if ~ any(R(:))
  % -------------------------------------------------------------------
  % R = 0: Stabilizing controller
  % -------------------------------------------------------------------
    controller_text = 'Stabilizing controller design';
    fprintf ('\n------------------------------------\n');
    fprintf ('%s', controller_text);
    fprintf ('\n------------------------------------\n');

    % -----------------------------------------------------------------
    % Formulate the optimization problem.
    theta = sdpvar (N,n);         % Define theta as unknown variable of
                                  % dimension Nxn
    % There is an implicit constraint that Hx*theta is symmetric. We
    % enforce it by introducing an auxiliary symmetric matrix X and
    % requiring X = Hx*theta.
    X = sdpvar (n,n,'symmetric');

    % Setup the constraints
    F  = [ [X theta'*Hxp' ; Hxp*theta X] >= 0; X == Hx*theta ];
    
    % -----------------------------------------------------------------
    % Solve the feasibility problem, no objective (set to [])
    optimize (F, [], sdpopt);
    % Get the numeric values from the solution
    ths = value (theta);    % Optimal theta
    Xs  = value (X);        % Optimal X

  else
  % -------------------------------------------------------------------
  % R ~= 0: LQR controller
  % -------------------------------------------------------------------
    controller_text = 'LQR controller design';
    fprintf ('\n------------------------------------\n');
    fprintf ('%s', controller_text);
    fprintf ('\n------------------------------------\n');
  
    % -----------------------------------------------------------------
    % Formulate the optimization problem.
    S = sdpvar (m,m,'symmetric'); % Define S as symmetric unknown variable
    theta = sdpvar (N,n);         % Define theta as unknown variable of
                                  % dimension Nxn
    % Similarly, define symmetric X = Hx*theta
    X = sdpvar (n,n,'symmetric');

    % Setup the constraints
    F  = [ [S  R^(1/2)*Hu*theta ; theta'*Hu'*R^(1/2)  X] >= 0;
           [X-eye(n,n)  Hxp*theta ; theta'*Hxp'  X] >= 0;
           X == Hx*theta ];
    
    % -----------------------------------------------------------------
    % Define the objective and solve the optimization problem
    optimize (F, trace(Q*X)+trace(S), sdpopt);
    % Get the numeric values from the solution
    ths = value (theta);    % Optimal theta
    Ss  = value (S);        % Optimal S
    Xs  = value (X);        % Optimal X

  end

  
  % -------------------------------------------------------------------
  % Calculate the controller and the resulting closed-loop eigenvalues
  % -------------------------------------------------------------------
  [sysd,A,B,~,~,n,m] = batch_system ();
  if any(R(:))
    % lqr command calculates the control gain in terms of u = -Kx, whereas
    % we consider u = Kx, so a negative sign is needed here.
    K_lqr = -lqr (sysd, Q, R);  % Compare with model-based design using lqr command
    fprintf ('K_lqr = \n');
    disp(K_lqr)
  end
  % Data-based design and the resulting eigenvalues
  K = Hu*ths/Xs;                % Recover K from the optimal solution to LMI
  eig_closed_loop = eig (A + B*K);

  fprintf ('K = \n');
  disp(K)
  fprintf ('eig_closed_loop = \n');
  disp(eig_closed_loop)


  % -------------------------------------------------------------------
  % Simulation of the closed-loop system
  % -------------------------------------------------------------------

  % -------------------------------------------------------------------
  % Closed-loop system
  sysd_cl = feedback (sysd, -K);

  % -------------------------------------------------------------------
  % Simulation
  x0 = [10 5 1 0];            % Initial state
  t_max = 10;                 % Simulate up to step t_max
  w = zeros (t_max+1,m);      % No reference to the closed loop
  x = lsim (sysd, w, [], x0); % Open-loop simulation
  [x_cl,t] = lsim (sysd_cl, w, [], x0);   % Closed-loop simulation
  u_cl = x_cl*K';             % Input to the closed-loop system

  % -------------------------------------------------------------------
  % Grahpical output
  figure (1)
  clf ()

  % The legend for all states
  leg = cell (1,n);
  for i = 1:n
    leg{i} = sprintf ('x_%d', i);
  end

  % Open loop behavior
  subplot (2,1,1)
  plot (t,x,'-.','linewidth',2);
  grid on
  xlabel ('t in s');
  ylabel ('x');
  legend (leg);
  title ('Open loop system');
  yl = [-x0(1), 5*x0(1) ];    % Limits for the states in the plots
  ylim(yl);

  % Resulting closed loop behavior
  subplot (2,1,2)
  hold on
  plot (t,x_cl,'-.','linewidth',2);
  [ts,us] = stairs (t,u_cl);
  plot (ts,us);
  grid on
  xlabel ('t in s');
  ylabel ('x, u');
  for i = n+1:n+m   % Add legend for all inputs
    leg{i} = sprintf ('u_%d', i-n);
  end
  legend (leg);
  title (['Closed loop system (',controller_text,')']);
  ylim (yl);

end


% ----------------------------------------------------------------------
%
% Helper functions
%
% ----------------------------------------------------------------------

% ----------------------------------------------------------------------
% Define discrete-time system of batch reactor
% 
%   [sysd,A,B,C,D,n,m] = batch_system ()
%
%    sysd:    system definition of discretized system
%    A,B,C,D: related system matrices
%    n,m:     number of states and inputs, respectively
%
% ----------------------------------------------------------------------
function [sysd,A,B,C,D,n,m] = batch_system ()

  % -------------------------------------------------------------------
  % Continuous-time system as given in [2]

  Ac = [  1.38   -0.2077  6.715 -5.676;
         -0.5814 -4.29    0      0.675;
          1.067   4.273  -6.654  5.893;
          0.048   4.273   1.343 -2.104 ];

  Bc = [ 0      0;
         5.679  0;
         1.136 -3.146;
         1.136  0; ];

  n = size (Ac,1);    % System order
  m = size (Bc,2);    % Number of inputs
  Cc = eye (n,n);     % Consider full state measurements
  Dc = zeros (n,m);

  sysc = ss(Ac,Bc,Cc,Dc); % Define continuous-time system 
  
  % -------------------------------------------------------------------
  % Discretization
  
  T = 0.1;                      % Sampling time
  sysd = c2d (sysc, T);         % Define discrete-time system
  [A,B,C,D] = ssdata (sysd);    % Extract model matrices

end


% ----------------------------------------------------------------------
% Collect data from the batch reactor system
% 
%   [u_t,x_t] = batch_data ()
%
% ----------------------------------------------------------------------
function [u_t,x_t] = batch_data ()

  % -------------------------------------------------------------------
  % Get the discrete-time system description
  [sysd,~,~,~,~,~,m] = batch_system ();

  % -------------------------------------------------------------------
  % Data collection by simulation of the discrete-time model
  % with suitable input sequence
  N       = 15;                     % Number of samples
  Phi_u   = 0.1;                    % Spectral density
  sigma_u = sqrt (2*pi*Phi_u);      % Standard deviation from spectral density
  u_t     = sigma_u*randn (N+1,m);  % Random signal of length (N+1)
  x_t     = lsim (sysd, u_t);       % Obtain states by simulation

end


% ----------------------------------------------------------------------
% Hankel matrix (the internal hankel() function is not useful for 
% vector-valued signals)
%
%   H (L,z)
%
%       L: Depth of the Hankel matrix
%       z: Signal sequence as N x m matrix where
%          N: the length of the sequence
%          m: the dimension of the signal
%
%   Returns the Hankel matrix
%
% ----------------------------------------------------------------------
function Hankel = H (L,z)

  N = size (z,1);
  m = size (z,2);
  Hankel = zeros (L*m,N-L+1);   % Initialize with zeros of the correct size

  for i = 1:N-L+1
    for j = 0:L-1
      Hankel(j*m+1:j*m+m,i) = z(i+j,:)';
    end
  end

end