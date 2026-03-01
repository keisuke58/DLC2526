% several plots with different frequencies
w = [1 2];  
 
% the loop over all plots with one gnuplot control script
for fig = 1:2,
 
  % generate the data that has to be plotted
  t = 0:0.01:12;          % the time vector
  x = [ sin(w(fig)*t); cos(w(fig)*t) ];  % the data
 
  % store it in one array (in columns)
  data = [ t'  x' ];
 
  % frequency as string
  ws = num2str (w(fig));
 
  % now change into the directoy, where the main tex-file is located;
  % for this, store current directory for restoring it later
  current_dir = pwd ();  % store current dir
  cd ('../paper');    % change in tex main folder
 
  % save the data, e.g. in a subfolder anmed figures
  save (['figures/plot_',ws,'.dat'],'data','-ascii');
 
  % call gnuplot with the related plot-file
  system (['frequency=',ws,' gnuplot figures/plot.plt']);
 
  % make a pdf file from the graphics
  system (['ps2pdf -DEPSCrop figures/plot_',ws,'.eps figures/plot_',ws,'.pdf']);
 
  % restore the directory
  cd (current_dir);
 
end;