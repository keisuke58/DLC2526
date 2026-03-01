% ---------------------------------------------------------------------
%
% DLC exercise on learning functions with Gaussian process regression
%
% ---------------------------------------------------------------------
%
% Main function
%
%   DLCEx06_GP_Sol (xs,n)
%
%   xs:      Column vector of inputs for prediction
%            Default xs = (-10:0.1:10)'
%    n:      Number of training points
%            Default n = 50
%
% ---------------------------------------------------------------------
%
% (c) 2026 Torsten Lilge & Mingzhou Yin, Institut für Regelungstechnik
%                                        Leibniz Univerität Hannover
%
% ---------------------------------------------------------------------

function DLCEx06_GP_Sol (varargin)

  % -------------------------------------------------------------------
  % Parameters
  % -------------------------------------------------------------------

  f = @(x) sin (x) + cos (1.5*x); % anonymous function to be learned

  % Default values
  xs = (-10:0.1:10)';             % column vector of inputs for prediction
  n = 50;                         % number of training points

  % Arguments from the user
  if nargin > 0
    xs = varargin{1};             % first arg: xs
    if nargin > 1
      n = varargin{2};            % second arg: n
      if nargin > 2
        warning ('only 2 arguments expected, ignoring the rest');
      end
    end
  end

  sigma_w = 0.1;                  % standard deviation of measurement error


  % -------------------------------------------------------------------
  % Gaussian process regression
  % -------------------------------------------------------------------

  rng (1,'twister');              % set the random number generator

  % Training data
  x = rand(n,1) * 20 - 10;        % random input subject to uniform distribution in (-10, 10)
  y = f(x) + sigma_w * randn (n,1);     % obtain noisy measurements

  % Hyperparameter optimization
  % Anonymous function of the -log_marginal_likelihood
  f_hyper = @(theta) y'/(Km(x,x,theta(1),theta(2))+sigma_w^2*eye(n))*y + ...
                     log(det(Km(x,x,theta(1),theta(2))+sigma_w^2*eye(n)));
  % Solve for theta_opt by fmincon
  theta_opt = fmincon(f_hyper,[1;1],[],[],[],[],[0;0],Inf(2,1));

  % Matrix of all theta values to be tested
  theta = [1 1; 1 0.5; 1 3; 10 1; theta_opt'];

  for ii = 1:5
    sig_eta2 = theta(ii,1);
    l = theta(ii,2);
    
    % Compute the posterior distribution
    K_x_x   = Km (x, x, sig_eta2, l) + sigma_w^2*eye(n);    % prior covariance of measurements
    K_xs_x  = Km (xs, x, sig_eta2, l);            % prior cross-covariance
    K_xs_xs = Km (xs, xs, sig_eta2, l);           % prior covariance of prediction points
    m = K_xs_x / K_x_x * y;                       % posterior mean
    K = K_xs_xs - K_xs_x / K_x_x * K_xs_x';       % posterior covariance
    
    % Compute standard deviations of posterior predictions for drawing a two
    % standard deviation bound around the mean.
    sigma_s = sqrt (diag(K));
    
    N = 3;                        % number of samples to generate
    ys = mvnrnd(m,K,N);           % generate samples by mvnrnd
    
    % Plots
    figure (ii)
    clf ();
    hold on;
    leg = {'\pm 2\sigma range of prediction' 'True function values' 'Mean prediction' 'Measured values' 'Samples of posterior prediction'};
    fill ([xs ; flip(xs)], [m + 2*sigma_s ; flip(m - 2*sigma_s)], [0.96,0.98,1.00]);
    plot (xs, f (xs),'-.','color',[0.8,0.5,0.0],'linewidth',2);
    plot (xs,m,'-.','color',[0.4,0.6,0.8],'linewidth',2);
    plot (x, y, 'ok','markersize',8,'linewidth',2);
    for i = 1:N
      plot (xs,ys(i,:),'-.','color',[0.50+i/8/N,0.50+i/4/N,0.9-i/4/N],'linewidth',1);
    end
    grid on;
    xlabel ('x');
    ylabel ('y');
    ylim ([-3, 3]);
    legend (leg);
    legend ('location','southeast');
  end

end



% ---------------------------------------------------------------------
%
% function for the covarince matrix
%
%   Km (x1, x2, sig_eta2, l)
%
%   x1, x2:  Inputs to the covarince matrix
%   sig_eta2:    Scaling parameter of the squared exponential kernel
%   l:       Characteristic length-scale of the squared exponential kernel
%
% ---------------------------------------------------------------------

function Kx = Km (x1, x2, sig_eta2, l)
  n1 = length (x1);         % number of inputs in x1
  n2 = length (x2);         % number of inputs in x2
  Kx = zeros (n1,n2);       % initialize zero matrix of appropriate size
  for i = 1:n1              % loop over all inputs in x1
    for j = 1:n2            % loop over all inputs in x2
      Kx(i,j) = k (x1(i), x2(j), sig_eta2, l);  % kernel function
    end
  end
end


% ---------------------------------------------------------------------
%
% function for the squared exponential kernel
%
%   k (x1, x2, sig_eta2, l)
%
%   x1, x2:  Inputs to the kernel
%   sig_eta2:    Scaling parameter
%   l:       Characteristic length-scale
%
% ---------------------------------------------------------------------

function kx = k (x1, x2, sig_eta2, l)
  kx = sig_eta2 * exp (-(x1-x2)^2/2/l^2);
end