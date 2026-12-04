function save_gif_frame(fig, gifname, first, delay, res)
% Append the current figure to an animated GIF (works in MATLAB and GNU Octave, headless).
if nargin < 4, delay = 0.08; end
if nargin < 5, res = 80; end
tmp = [tempname '.png'];
print(fig, tmp, '-dpng', sprintf('-r%d', res));
rgb = imread(tmp); delete(tmp);
if exist('OCTAVE_VERSION', 'builtin')
  % Octave: imwrite quantizes an RGB frame itself (GraphicsMagick), with a good palette
  if first
    imwrite(rgb, gifname, 'gif', 'LoopCount', Inf, 'DelayTime', delay);
  else
    imwrite(rgb, gifname, 'gif', 'WriteMode', 'append', 'DelayTime', delay);
  end
else
  % MATLAB: GIF frames must be indexed images
  [ind, map] = rgb2ind(rgb, 256, 'nodither');
  if first
    imwrite(ind, map, gifname, 'gif', 'LoopCount', Inf, 'DelayTime', delay);
  else
    imwrite(ind, map, gifname, 'gif', 'WriteMode', 'append', 'DelayTime', delay);
  end
end
end
