% ---------------------------------------------------------------------
%
% DLC exercise on using Willems' Lemma for simulation
%
% ---------------------------------------------------------------------
%
% Main function
%
%   DLCEx02_WLSimulation_Sol ()
%   DLCEx02_WLSimulation_Sol (Lp, u1)
%   DLCEx02_WLSimulation_Sol (Lp, u1, u2)
%
%   Lp: length of the input sequence  (Lp = 80)
%   u1: function for the first input  (default u1 = @(t) cos(t))
%   u2: function for the second input (default u2 = @(t) 0.5*sin(1.75*t))
%
% ---------------------------------------------------------------------
%
% (c) 2025 Torsten Lilge & Mingzhou Yin, Institut für Regelungstechnik
%                                        Leibniz Univerität Hannover
%
% ---------------------------------------------------------------------

function DLCEx02_WLSimulation_Sol (varargin)

  % -------------------------------------------------------------------
  % Check the parameters
  % -------------------------------------------------------------------
  
  % Default values
  Lp = 80;
  u1 = @(t) cos(t);
  u2 = @(t) 0.5*sin(1.75*t);

  if (nargin > 0)
    Lp = varargin{1};
    if nargin > 1
      u1 = varargin{2};
      if nargin > 2
        u2 = varargin{3};
        if nargin > 3
          warning ('more than 3 argument given, ignoring them');
        end
      end
    end
  end


  % -------------------------------------------------------------------
  % Preliminary definitions
  % -------------------------------------------------------------------

  % -------------------------------------------------------------------
  % Check the system Matlab/Octave
  if exist ('OCTAVE_HOME','builtin') == 5
    pkg load control;           % Load the control package if we're on Octave
  end

  T = 0.2;                      % Sampling time
  rng (3,'twister');            % preset the random generator

  % -------------------------------------------------------------------
  % System

  % Parameters
  J1 = 0.5;    % J1 mass
  J2 = 1.0;    % J2 mass
  k  = 1.2;    % k spring constant
  d1 = 0.05;   % d1 damping constant
  d2 = 0.10;   % d2 damping constant

  % Model definition
  Ac = [   0     0     1      0;
           0     0     0      1;
         -k/J1  k/J1 -d1/J1   0;
          k/J2 -k/J2   0    -d2/J2 ];
  Bc = [  0      0;
          0      0;
         1/J1    0;
          0    -1/J2 ];
  Cc = [ 1 0 0 0 ;
         0 1 0 0 ];
  Dc = [ 0 0;
         0 0 ];

  sysc = ss(Ac,Bc,Cc,Dc);     % define continuous-time state-space model
  sysd = c2d(sysc, T);        % discretize the model
  [A,B,C,~] = ssdata (sysd);  % system matrices in discrete-time

  % System dimensions
  n = size (A,1);        % system order
  m = size (B,2);        % number of inputs
  p = size (C,1);        % number of outputs


  % -------------------------------------------------------------------
  % Data collection
  % -------------------------------------------------------------------

  % Input data for data collection
  nu      = n;                  % Set minimal length nu of init sequence
  L       = nu+Lp;              % Total trajectory length
  N       = (m+1)*(L+n)-1;      % Minimum possible number of samples
  Phi_u   = 0.05;               % Spectral density
  sigma_u = sqrt (2*pi*Phi_u);  % Standard deviation from spectral density
  u_t     = sigma_u*randn (N,m);% Random input (length N, dimension m)
  y_t     = lsim (sysd, u_t);   % Get the output data

  % Test for persistence of excitation (rank of Hankel matrix)
  r_H = rank (H (L+n,u_t));
  if r_H < m*(L+n)
    error ('The input is not persistently excited of order (L+n).');
  end


  % -------------------------------------------------------------------
  % Hankel matrix and alpha
  % -------------------------------------------------------------------

  % Construct Hankel matrices for data-based simulation
  HuL  = H (L,u_t);             % The input Hankel matrix of depth L
  HyL  = H (L,y_t);             % The output Hankel matrix of depth L
  Hynu = HyL(1:nu*p,:);         % The output Hankel matrix of depth nu

  t = (0:T:(Lp-1)*T)';          % Sampling times of the input
  ub_real  = [ u1(t) u2(t) ];   % The real input sequence of u1 and u2 (Lp x m)

  ub_col = ub_real';            % Stacking the input sequence into
  ub_col = ub_col(:);           % a column vector (Lp*m x 1)

  % Since the system starts at rest, the first nu elements in ubar and ybar
  % are zeros (negative times)
  yb_nu = zeros(nu*p,1);        % Output initial condition (nu*p x 1)
  ub = [zeros(nu*m,1); ub_col]; % Input condition (L*m x 1)

  alpha = pinv([HuL;Hynu])*[ub;yb_nu];  % Solve alpha using the pseudo-inverse
  % alpha = [HuL;Hynu]\[ub;yb_nu];

  % -------------------------------------------------------------------
  % Calculating the output sequence
  % -------------------------------------------------------------------

  yb = HyL*alpha;               % Calculate yb from Hankel matrix and alpha
  yb = yb(nu*p+1:end);          % Exclude the initial condition part from yb

  yb = reshape(yb,p,[]);
  yb = yb';                     % Reshape yb to (Lp x p)

  % For evaluation, simulate the real output with the model
  yb_real = lsim (sysd, ub_real);


  % -------------------------------------------------------------------
  % Graphical output
  % -------------------------------------------------------------------

  % Graphical output
  figure (1)
  clf ();

  % Second subplot with outputs (y_real compared to yb)
  leg = cell (1,3*p);
  for j = 1:p
    hold on
    grid on
    plot (t,yb_real(:,j),'linewidth',1.5);
    plot (t,yb(:,j),'linewidth',1.5);
    plot (t,yb(:,j)-yb_real(:,j),'linewidth',1.5);
    leg{3*j-2} = ['y_{',num2str(j),'t}'];
    leg{3*j-1} = ['y_{b',num2str(j),'t}'];
    leg{3*j}   = ['y_{b',num2str(j),'t}-y_{',num2str(j),'t}'];
  end
  xlim ([t(1),t(end)]);
  xlabel ('t in s');
  ylabel ('y_t');
  title ('Output sequence y_t');
  legend (leg);

end


% ----------------------------------------------------------------------
%
% Helper function
%
% ----------------------------------------------------------------------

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