% ---------------------------------------------------------------------
%
% DLC exercise on using reinforcement learning for control
%
% ---------------------------------------------------------------------
%
% Main function
%
%   DLCEx05_RL (Q, R)
%
%   Q:       state weighting matrix in the LQR problem, default I
%   R:       input weighting matrix in the LQR problem, default I
%
% ---------------------------------------------------------------------
%
% (c) 2026 Torsten Lilge & Mingzhou Yin, Institut für Regelungstechnik
%                                        Leibniz Univerität Hannover
%
% ---------------------------------------------------------------------

function DLCEx05_RL (varargin)

  % -------------------------------------------------------------------
  % General definitions
  % -------------------------------------------------------------------

  % Check the system Matlab/Octave
  if exist ('OCTAVE_HOME','builtin') == 5
    pkg load control;     % Load the control package if we're on Octave
  end
  rng (4,'twister');            % Set the random number generator
  Phi   = 0.1;                  % Spectral density for PE sequence
  sigma = sqrt (2*pi*Phi);      % Standard deviation from spectral density
  [sysd,A,B,~,~,n,m] = batch_system ();  % Model information

  % -------------------------------------------------------------------
  % Parameters
  % -------------------------------------------------------------------

  % The arguments of the user
  Q = eye (n,n);          % Default Q = I
  R = eye (m,m);          % Default R = I
  if nargin > 0
    Q = varargin{1};    % Second arg: Q
    if nargin > 1
      R = varargin{2};  % Third arg: R
      if nargin > 2
        warning ('only 2 arguments Q and R expected, ignoring the rest');
      end
    end
  end
  
  Q_bar = 0;%?                  % The block diagonal matrix from Q and R

  N_on = 0;%?                   % Minimum data length for on-policy method
  N_off = 0;%?                  % Minimum data length for off-policy method

  % -------------------------------------------------------------------
  % Collect data for initial stabilizing K and the off-policy method 
  % -------------------------------------------------------------------

  ut = 0;%?                      % Random signal of length N_off
  [~, ~, xt] = 0;%?              % Simulation by lsim
  
  % Construct Z by taking first eta=n+m data points
  Z = 0;%?
  if rank(Z) < 0;%?   % Check to guarantee the rank condition
    error ('Z is singular');
  end
  ZQZ = 0;%?          % Calculate Z^T*Q_bar*Z for off-policy Q-learning

  % Initial stabilizing K by data-driven dead-beat design
  K = dead_beat (ut, xt);
  max_lambda = max (abs (eig (A - B*K)));
  if max_lambda > 0.01
    error ('dead-beat design failed, max. abs. eigenvalue is %d\n', max_lambda);
  end

  % -------------------------------------------------------------------
  % Policy iteration algorithm
  % -------------------------------------------------------------------

  tic
  K_pi = 0;%?             % Initialize with dead-beat controller
  K_diff = 1;
  while (K_diff > 1e-6)   % Loop until K_new only differs marginally from K_pi
    % Solve P by dlyap command
    P = 0;%?

    % Compute next K_pi from P
    K_new = 0;%?                    % Compute new K
    K_diff = 0;%?                   % Get norm of the diff. to previous K_pi
    K_pi = 0;%?                     % Store new K
  end
  t_pi = toc;

  % -------------------------------------------------------------------
  % On-policy Q-learning algorithm
  % -------------------------------------------------------------------

  tic
  K_on = 0;%?             % Initialize with dead-beat controller
  K_diff = 1;
  while (K_diff > 1e-6)   % Loop until K_new only differs marginally from K_on
    % Simulate the closed-loop system with u = -K*x + e, with e being PE signal
    % To avoid calculating u afterwards, we consider output equation 
    % y = u = -K*x + e by specifying C_cl = -K and D_cl = I
    A_cl = 0;%?
    B_cl = 0;%?
    C_cl = 0;%?
    D_cl = 0;%?
    sysd_cl = 0;%?                                % Define closed-loop system
    e = 0;%?                                % PE input to the closed-loop
    % Simulate the closed-loop system with lsim (note that y = u here)
    [ut_on, ~, xt_on] = 0;%?                % Simulation by lsim
    % Solve the Bellman equation
    theta = bellman (xt_on, ut_on, Q_bar, K_on);

    % Compute next K_on from theta
    theta_uu = 0;%?                         % Extract theta_uu
    theta_ux = 0;%?                         % Extract theta_ux
    K_new = 0;%?                            % Compute new K
    K_diff = 0;%?                           % Get norm of the diff. to previous K_on
    K_on = 0;%?                             % Store new K
  end
  t_on = toc;

  % -------------------------------------------------------------------
  % Off-policy Q-learning algorithm
  % -------------------------------------------------------------------

  tic
  K_off = 0;%?            % Initialize with dead-beat controller
  K_diff = 1;
  while (K_diff > 1e-6)   % Loop until K_new only differs marginally from K_off
    Yi = 0;%?                                 % Construct Y_i
    % Solve theta by dlyap command
    theta = 0;%?

    % Compute next K_off from theta
    theta_uu = 0;%?                         % Extract theta_uu
    theta_ux = 0;%?                         % Extract theta_ux
    K_new = 0;%?                            % Compute new K
    K_diff = 0;%?                           % Get norm of the diff. to previous K_off
    K_off = 0;%?                            % Store new K
  end
  t_off = toc;
  
  % -------------------------------------------------------------------
  % Display results
  % -------------------------------------------------------------------
  
  tic
  K_lqr = lqr (sysd, Q, R)
  t_lqr = toc

  K_pi
  t_pi

  K_on
  t_on

  K_off
  t_off

end



% ----------------------------------------------------------------------
% Solve the Bellman equation for the on-policy Q-learning algorithm
%
%   theta = bellman (xt, ut, Q_bar, K)
%
%   xt:    state sequence of length N
%   ut:    input sequence of length N
%   Q_bar: block diagonal matrix from Q and R
%   K:     control gain
%
% ----------------------------------------------------------------------

function theta = bellman (xt,ut,Q_bar,K)

  % Get dimensions from the sequences
  N = 0;%?              % Data length
  n = 0;%?
  m = 0;%?
  r = n+m;
  nn = r*(r+1)/2;

  % Construct z and zeta
  % Remember: the sequences xt and ut are given by one row vector
  %           per time instance. Therefore, z and zeta will also
  %           have one row vector per time instance, whereas in the
  %           slides, they are column vectors.
  z = 0;%?
  zeta = 0;%?

  % Define zero matrices of appropriate sizes for FT and G
  % where FT is F transpose as used in the eqatuion
  %   F'*vec_bar(theta) = G
  % Note that FT contains z_tilde - zeta_tilde as row vectors.
  FT = 0;%?
  G  = 0;%?

  % Fill FT and G by each row
  for i = 1:N-1
    % Use the given map_quadratic_monomials function to convert z_t and
    % zeta_t+1 to z_t_tilde and zeta_t+1_tilde
    z_tilde = 0;%?
    zeta_tilde = 0;%?
    
    FT(i,:) = 0;%?
    G(i) = 0;%?
  end

  % Solve for the non-redundant vector form of theta
  theta_v = 0;%?

  % Revert theta_v back to symmetric matrix form
  % Define a zero array of correct size for theta
  theta = zeros (r,r);
  % Construct the theta matrix back
  loc = 1;
  % Lower diagonal part
  for i = 1:r
    theta(i:end,i) = theta_v(loc:loc+r-i);
    loc = loc+r-i+1;
  end
  % Fill upper diagonal part by symmetry
  theta = theta + theta' - diag(diag(theta));
  
end


% ----------------------------------------------------------------------
% Data-driven design of a dead-beat controller via state feedback
%
%   K_db = dead_beat (ut, xt)
%
%    ut:    input data (persistently exciting)
%    xt:    state measurements
%
% ----------------------------------------------------------------------
function K_db = dead_beat (ut,xt)

  % The require Hankel matrices
  h0x = 0;%?
  h1x = 0;%?
  h0u = 0;%?

  % Gamma_A and Xi from h0x
  Gamma = 0;%?
  Xi = 0;%?

  % Define A_bar and B_bar
  A_bar = 0;%?
  B_bar = 0;%?

  % Design the dead-beat contoller by pole placement to all zero poles
  % Attention: place command in matlab does not allow all zero poles.
  %            Use some very small random values instead.
  H_bar = 0;%?

  % Compute the stabilizing controller K
  K_db  = 0;%?

end


% ------------------------------------------------------------------------
% The mapping from z to z_tilde with no redundant quadratic monomials, 
% where z and z_tilde are assumed to be row vectors.
%
%     z_tilde = map_quadratic_monomials (z)
%
% ------------------------------------------------------------------------
function z_tilde = map_quadratic_monomials (z)

  r = length(z);
  % Reshape kron(z,z) as a symmetric matrix
  kz = reshape(kron(z,z),r,r);
  % Keep diagonal elements & double non-diagonal elements
  kz = 2*kz-diag(diag(kz));
  % Extract lower-diagonal part into a row vector
  z_tilde = zeros(1,r*(r+1)/2);
  loc = 1;
  for i = 1:r
    z_tilde(loc:loc+r-i) = kz(i:end,i);
    loc = loc+r-i+1;
  end

end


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