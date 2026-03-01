% ---------------------------------------------------------------------
%
% DLC exercise on VRFT
%
% Based on the example from the paper
%     M.C. Campi, A.Lecchini and S.M. Savaresi:
%     Virtual Reference Feedback Tuning: a direct method
%     for the design of feedback controllers
%     Automatica, 2002, 38, 1337-1346
%
% ---------------------------------------------------------------------
%
% Main function
%
%   DLCEx01_VRFT ()
%   DLCEx01_VRFT (L_type)
%   DLCEx01_VRFT (L_type, Phi_d)
%
%   L_type: 1 -> L(z) = 1 (default)
%           2 -> L(z) = (1 - M(z))*M(z)
%           3 -> L(z) = (1 - M(z))*M(z)/sqrt(Phi_u)
%   Phi_d:  Spectral density of the measurement noise, default Phi_d = 0
%
% ---------------------------------------------------------------------
%
% (c) 2025 Torsten Lilge & Mingzhou Yin, Institut für Regelungstechnik
%                                        Leibniz Univerität Hannover
%
% ---------------------------------------------------------------------

function DLCEx01_VRFT (varargin)

  % -------------------------------------------------------------------
  %
  % Problem setup
  %
  % -------------------------------------------------------------------

  % -------------------------------------------------------------------
  % Preliminary definitions
  % -------------------------------------------------------------------

  % -------------------------------------------------------------------
  % Check the system Matlab/Octave
  if exist ('OCTAVE_HOME','builtin') == 5
    pkg load control;       % Load the control package if we're on Octave
  end

  T = 0;%?;                 % Sampling time
  z = tf ('z',T);           % Define z as discrete-time transfer function
  rng (2,'twister');        % Preset the random number generator

  % -------------------------------------------------------------------
  % System as given in the paper

  Pz = 0;%?;

  % -------------------------------------------------------------------
  % Closed loop reference as given in the paper

  w0 = 0;%?;
  a  = 0;%?;

  Mz = 0;%?;

  % -------------------------------------------------------------------
  % Bode plot of Pz and Mz. Define the omega interval from
  % 1 to 60 and use 500 values logarithmically within this interval
  % for plotting.

  figure (1);
  clf ();
  w = logspace (0,log10(60),500);   % Omega interval for the plot
  bode (Pz, Mz, w);                 % Bode plot
  grid on;                          % Switch grids on


  % -------------------------------------------------------------------
  % Data collection
  % -------------------------------------------------------------------

  % -------------------------------------------------------------------
  % Input data for data collection

  N       = 0;%?;               % Number of samples
  Phi_u   = 0;%?;               % Spectral density
  sigma_u = 0;%?;               % Standard deviation from spectral density
  u_t     = sigma_u*randn (N,1);% Random signal
  t       = 0:T:(N-1)*T;        % Vector of time steps


  % -------------------------------------------------------------------
  % Parameters
  % -------------------------------------------------------------------

  Lz = 0;%?;          % Default filter: L(z) = 1
  Phi_d = 0;%?;       % Default measurement noise value：Phi_d = 0

  % Get the parameters possibly given by the user (nargin, varargin)
  if nargin > 0;%?
    switch (varargin{1})
      case 2
        Lz = 0;%?;
      case 3
        Lz = 0;%?;
    end
    if nargin > 0;%?
      Phi_d = 0;%?;
    end
  end

  sigma_d = 0;%?;               % Standard deviation of noise from spectral density

  % -------------------------------------------------------------------
  % Get the output data from the process and the virtual reference model

  y_t = 0;%?;
  % Add noise if desired
  y_t = y_t + 0;%?;

  % Invert Mz and make it causal by adding an apropriate delay since lsim
  % cannot simulate non-causal models.
  % Then the virtual reference can be computed by simulating this
  % inverse model with y_t as input
  [num, den] = tfdata (Mz, 'vector');
  n_M = find(den~=0);                 % Vectors from tfdata have all the same length
  m_M = find(num~=0);                 % and are filled from the left with 0 for polys
  nm = m_M(1) - n_M(1);               % with smaller degree. Find the first nonzero
                                      % element in nom and den to determine the delay.

  Mzi = 0;%?;
  r_t = 0;%?;
  % Revert the delay in r_t using circshift
  r_t = 0;%?;

  % -------------------------------------------------------------------
  % Graphical output for evaluation
      
  figure (2);
  clf ();

  subplot (2,1,1)
  hold on
  plot (t, u_t);
  plot (t, y_t);
  grid on;
  xlim ([t(1),t(end)]);
  xlabel ('t');
  ylabel ('u_t, y_t');
  legend ('u_t','y_t');
  title ('Collected data');

  subplot (2,1,2)
  hold on
  yr_t = lsim (Mz, r_t);  % verify reference signal
  plot (t, r_t);
  plot (t, y_t - yr_t);   % error between colletcted y and y from virtual reference signal
  grid on;
  xlim ([t(1),t(end)]);
  xlabel ('t');
  ylabel ('r_t, y_t - M(z)r_t');
  legend ('r_t','y_t - M(z)r_t');
  title ('Test: virt. ref. r_t and y_t - M(z) r_t');


  % -------------------------------------------------------------------
  %
  % Controller design
  %
  % -------------------------------------------------------------------

  % Error between reference and y
  e_t = 0;%?;    % unfiltered error

  % Filtered input and error
  uL_t = 0;%?;
  eL_t = 0;%?;
  phiL_t = 0;%?;
  theta = 0;%?
  
  fprintf ('theta = \n');
  disp(theta)
  fprintf ('\n');

  % -------------------------------------------------------------------
  % Resulting closed loop
  Mzhat = 0;%?;

  % -------------------------------------------------------------------
  % Bode plot and step response of the closed loop compared to desired one
  figure (100);
  clf ();
  bode (Mz, Mzhat, logspace (0,log10(60),500));
  legend ('Desired','Closed loop');

  figure (200);
  clf ();
  step (Mz, Mzhat, 2.5);
  legend ('Desired','Closed loop');

  % -------------------------------------------------------------------
  % Squared error sum in step response
  y_real = step (Mz, 2.5);
  y_hat = step (Mzhat, 2.5);
  e = y_real - y_hat;

  fprintf ('Squared error sum of step response: %e\n', e'*e);

end




% ---------------------------------------------------------------------
%
% Used internal functions
%
% ---------------------------------------------------------------------

% ---------------------------------------------------------------------
%
% The following function returns the controller
%
%   beta (T)
%   beta (T, theta)
%
%      T:     sampling time
%      theta: parameter vector
%
% If theta is not given, this function returns the vector beta(z)
% with all transfer functions from u to phi. If theta is given, this
% function returns the final controller transfer function K(z,theta)
%
% ---------------------------------------------------------------------
function b = beta (T, varargin)

  % Number of basis functions
  n_beta = 6;

  % Input parameter check
  final_tf = 0;              % 0: return basis functions (default)
  if nargin > 1
    theta = 0;%?;            % obtain theta parameters
    final_tf = 1;            % 1: return final controller
  end

  % Numerator and denominator for z^5/(z^5-z^4)
  b_den_0 = 0;%?;
  b_num_0 = 0;%?;
  % Define a cell array for all numerators and denmoninators
  b_den = 0;%?;              % cell array n_beta x 1 (column, one input, n_beta outputs)
  b_num = 0;%?;

  for i = 1:n_beta
    b_den{i} = 0;%?;         % i-th denominator (all the same)
    b_num{i} = 0;%?;         % i-th numerator by shifting to the right
  end

  % Transfer function from input to the n_beta outputs of all
  % basis transfer functions
  b = 0;%?;

  % Calculate the final tf K(z,theta) if desired
  if final_tf
    % tf_add_all_y: tf with 6 inputs and 1 output (row), elements are static gains theta_i
    tf_add_all_y = 0;%?;
    b = series (b, tf_add_all_y); % resulting tf, one input, one output,
                                  % theta_1*beta_1(z) + theta_2*beta_2(z) + ...
  end

end
