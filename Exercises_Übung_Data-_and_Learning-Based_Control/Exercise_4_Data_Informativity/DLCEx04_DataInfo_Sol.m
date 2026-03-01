% ---------------------------------------------------------------------
%
% DLC exercise on data informativity of measured datasets
%
% Required packages:
%   yalmip: add to path
%   sedumi: add to path and run command "install_sedumi"
%
% Methods based on 
%   [1] van Waarde, H. J.; Eising, J.; Trentelman, H. L. & Camlibel,
%       M. K.: Data Informativity: A New Perspective on Data-Driven
%       Analysis and Control. IEEE Transactions on Automatic Control,
%       2020, 65, 4753-4768.
%
% Example system considered here
%   [2] De Persis, C. & Tesi, P.: Formulas for Data-Driven Control:
%       Stabilization, Optimality, and Robustness. IEEE Transactions on
%       Automatic Control, 2020, 65, 909-924.
%   [3] Walsh, G. & Ye, H.: Scheduling of networked control systems.
%       IEEE Control Systems Magazine, 2001, 21, 57-65.
%
% ---------------------------------------------------------------------
%
% Main function
%
%   DLCEx04_DataInfo_Sol (d)
%
%       d: number of dataset (1, 2 or 3), default d = 1
%
% ---------------------------------------------------------------------
%
% (c) 2025 Torsten Lilge & Mingzhou Yin, Institut für Regelungstechnik
%                                        Leibniz Univerität Hannover
%
% ---------------------------------------------------------------------

function DLCEx04_DataInfo_Sol (varargin)
  
  % -------------------------------------------------------------------
  % General definitions
  % -------------------------------------------------------------------

  % -------------------------------------------------------------------
  % Check the system Matlab/Octave
  if exist ('OCTAVE_HOME','builtin') == 5
    pkg load control;     % Load the control package if we're on Octave
  end


  % -------------------------------------------------------------------
  % Parameters
  % -------------------------------------------------------------------

  % -------------------------------------------------------------------
  % The argument from the user
  d = 1;                  % Default d = 1
  if nargin > 0
    d = varargin{1};      % Assign first arg to d
    if nargin > 1
      warning ('Only 1 argument d expected, ignoring the rest');
    end
  end

  d_allowed = [1 2 3];    % d can only be 1, 2, or 3
  if ~ (isscalar (d) && ~ isempty (d_allowed (d_allowed==d)))
    error ('First argument d must be an integer between %d and %d',...
           d_allowed(1), d_allowed (end));
  end


  % -------------------------------------------------------------------
  % Read collected data and build Hankel matrices
  % -------------------------------------------------------------------
  data_u = sprintf ('data_u_%d.dat', d);  % Get file name of data for u
  data_x = sprintf ('data_x_%d.dat', d);  % Get file name of data for x
  if ~ (exist (data_u, 'file') && exist (data_x, 'file'))
    error (['\n  File\n    %s and/or\n    %s\n  not found!\n',...
            '  Please download the data files from Stud.IP\n',...
            '  and put them into the same folder as this script.'],...
           data_u, data_x);
  end

  % Read collected data
  u_t = load (data_u);        % Load input sequence
  x_t = load (data_x);        % Load state sequence
  N = size (u_t,1) - 1;       % data length, u_t/x_t has a length of (N+1)

  % The required Hankel matrices
  Hu  = H (1, u_t(1:N,:));    % U-
  Hx  = H (1, x_t(1:N,:));    % X-
  Hxp = H (1, x_t(2:N+1,:));  % X+

  [sysd,A,B,~,~,n,m] = batch_system (); % Get the system for comparison


  % -------------------------------------------------------------------
  % Data informativity for system identification
  % -------------------------------------------------------------------

  fprintf ('\n');
  fprintf ('--------------------------------------------------------------\n');
  fprintf (' Testing data %d for informativitiy for system identification\n', d);
  fprintf ('--------------------------------------------------------------\n');
  fprintf ('\n');

  % Test the rank condition
  Hxu = [ Hx ; Hu ];
  if rank (Hxu) == n+m
    fprintf ('Data is informative for system identification\n');
    M  = Hxp * pinv (Hxu);    % [As Bs]
    % A & B of the discretized system
    As = M(:,1:n)
    Bs = M(:,n+1:end)
    A_error = As - A    % Difference of estimated and real A
    B_error = Bs - B    % Difference of estimated and real B
  else
    fprintf ('Data is NOT informative for system identification\n');
  end


  % -------------------------------------------------------------------
  % Data informativity for controllability
  % -------------------------------------------------------------------

  fprintf ('\n');
  fprintf ('--------------------------------------------------------------\n');
  fprintf (' Testing data %d for informativitiy for controllability\n', d);
  fprintf ('--------------------------------------------------------------\n');
  fprintf ('\n');

  ok = '';    % Flag for result
  % Test the rank conditions
  if rank (Hxp) < n
    
    ok = ' NOT';  % First condition not met
  
  else

    sigma = eig (Hx * pinv (Hxp));  % Get eigenvalues

    % Loop over all required lambdas
    for i = 1:n
      lambda = 1/sigma(i);
      fprintf ('    Test %02d/%02d: lambda = %10.3e ... ', i, n, lambda);
      if rank (Hxp - lambda*Hx) == n
        fprintf ('OK\n');
      else                      % Exit the loop when condition not met
        fprintf ('NOT OK\n');
        ok = ' NOT';
        break
      end
    end
  
  end

  fprintf ('\n');
  fprintf ('Data is%s informative for controllability\n', ok);



  % -------------------------------------------------------------------
  % Data informativity for stabilizability
  % -------------------------------------------------------------------

  fprintf ('\n');
  fprintf ('--------------------------------------------------------------\n');
  fprintf (' Testing data %d for informativitiy for stabilizability\n', d);
  fprintf ('--------------------------------------------------------------\n');
  fprintf ('\n');

  ok = '';    % Flag for result
  % Test the rank conditions
  if rank (Hxp - Hx) < n
    
    ok = ' NOT';  % First condition not met
  
  else

    sigma = eig (Hx * pinv (Hxp - Hx));  % Get eigenvalues

    % Loop over all required lambdas
    for i = 1:n
      lambda = 1/sigma(i) + 1;
      fprintf ('    Test %02d/%02d: lambda = %10.3e ... ', i, n, lambda);
      if rank (Hxp - lambda*Hx) == n
        fprintf ('OK\n');
      else                      % Exit the loop when condition not met
        fprintf ('NOT OK\n');
        ok = ' NOT';
        break
      end
    end
  
  end

  fprintf ('\n');
  fprintf ('Data is%s informative for stabilizability\n', ok);


  % -------------------------------------------------------------------
  % Data informativity for stabilization by state feedback
  % -------------------------------------------------------------------

  fprintf ('\n');
  fprintf ('--------------------------------------------------------------\n');
  fprintf (' Testing data %d for informativitiy for stabilization\n', d);
  fprintf ('--------------------------------------------------------------\n');
  fprintf ('\n');

  % Setup the solver for the LMIs
  sdpopt = sdpsettings('solver','sedumi','verbose',1,'debug',1,'warning',1);
  sdpopt.sedumi.numtol = 1e-6;
  sdpopt.sedumi.eps = 1e-9;

  % Formulate the LMI problem
  % Use X = Hx*theta for ensuring that this matrix is symmetric
  theta = sdpvar (N,n);         % Define theta as unknown variable in LMI
  X = sdpvar (n,n,'symmetric'); % Define X (placeholder for Hx*theta) as a
                                % symmetric matrix

  F  = [ [X Hxp*theta ; theta'*Hxp' X] >= 1e-6 ];  % The main LMI
  F  = [ F, X == Hx*theta ];                       % X = Hx*theta
  
  % Solve the LMI problem
  st = optimize (F, [], sdpopt);

  % Solution found?
  if st.problem         % st.problem = 0 indicates the problem is solved successfully
    fprintf ('Data is NOT informative for system stabilization\n');
  else
    fprintf ('Data is informative for system stabilization\n');
    % Get the valid numeric values from the solution
    ths = value (theta);
    Xs  = value (X);
    % Obtain K and check closed-loop eigenvalues
    K = Hu*ths/Xs
    eig_closed_loop = eig (A + B*K)
  end


  % -------------------------------------------------------------------
  % Data informativity for linear quadratic regulation
  % -------------------------------------------------------------------

  fprintf ('\n');
  fprintf ('--------------------------------------------------------------\n');
  fprintf (' Testing data %d for informativitiy for LQR\n', d);
  fprintf ('--------------------------------------------------------------\n');
  fprintf ('\n');
  
  % Formulate the LMI problem
  Q = eye (n,n);                % The state weighting matrix
  R = eye (m,m);                % The input weighting matrix
  % Use X = Hx*theta for ensuring that this matrix is symmetric
  theta = sdpvar (N,n);         % Define theta as unknown variable in LMI
  X = sdpvar (n,n,'symmetric'); % Define X (placeholder for Hx*theta) as a
                                % symmetric matrix
  
  F  = [ Hx*theta == X ];
  F  = [ F, Hu*theta == zeros(m,n) ];
  F  = [ F, Q*Hxp*theta == zeros(n,n) ];
  F  = [ F, [X Hxp*theta ; theta'*Hxp' X] >= 1e-9 ];

  % Solve the LMI problem
  sdpopt.sedumi.numtol = 1e-4;  % Numerically difficult, relax tolerance
  sdpopt.sedumi.eps = 1e-6;
  st = optimize (F, [], sdpopt);

  % Solution found?
  if st.problem         % st.problem = 0 indicates the problem is solved successfully
    fprintf ('Data is NOT informative for solving the LQR problem\n');
  else

    fprintf ('Data is informative for solving the LQR problem\n');

    % Solve for K: 1) solve LMI for P
    P  = sdpvar (n,n,'symmetric');  % Define P as unknown variable in LMI
    F  = [ P >= 0 ];                % P positive semidefinite
    F  = [ F, Hx'*P*Hx - Hxp'*P*Hxp - Hx'*Q*Hx - Hu'*R*Hu <= 0 ];   % L(P) <= 0
    
    % Solve the LMI problem
    st = optimize (F, -trace(P), sdpopt);

    % Solution found?
    if st.problem         % st.problem = 0 indicates the problem is solved successfully
      fprintf ('Error while solving LMI for P, error code: %d\n', st.problem);
    else

      % 2) solve for pseudoinverse of Hx that satisfies the requirement
      Ps = value (P);       % Optimal value of P
      X  = sdpvar (N,n);    % Define the pseudoinverse as unknown variable in LMI
      F  = [ Hx*X == eye(n,n) ];   % Condition for right pseudoinverse
      F  = [ F, (Hx'*Ps*Hx - Hxp'*Ps*Hxp - Hx'*Q*Hx - Hu'*R*Hu)*X == zeros(N,n) ]; % L(P)*Hx^# == 0

      % Solve the LMI problem
      sdpopt.sedumi.numtol = 1e-4;  % Numerically difficult, relax tolerance
      sdpopt.sedumi.eps = 1e-4;
      st = optimize (F, [], sdpopt);

      % Solution found?
      if st.problem
        fprintf ('Error while solving LMI for pseudoinverse Hx, error code: %d\n', st.problem);
      else
        Xs = value (X);     % Optimal value of the pseudoinverse
        % Obtain K and check closed-loop eigenvalues
        K = Hu*Xs
        eig_closed_loop = eig (A + B*K)
        % Compare it to the model-based LQR controller
        K_lqr = -lqr (sysd, Q, R)
      end
      
    end

  end

  fprintf ('\n');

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


% ----------------------------------------------------------------------
% Hankel matrix (the internal hankel() funciton is not useful for 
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