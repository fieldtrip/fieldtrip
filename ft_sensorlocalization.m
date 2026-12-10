function [grad] = ft_sensorlocalization(cfg, comp)

% FT_SENSORLOCALIZATION estimates the position of magnetometer sensors by fitting the
% measured field distribution to a model of the field distribution. It can use the
% fields generated either by small HPI-like coils that are modelled as magnetic
% dipoles, or by large circular coils.
%
% This implements the method described in Pfeiffer C, Andersen LM, Lundqvist D,
% Hämäläinen M, Schneiderman JF, Oostenveld R. Localizing on-scalp MEG sensors using
% an array of magnetic dipole coils. PLoS One. 2018 May 10;13(5):e0191111.
% doi:10.1371/journal.pone.0191111.
%
% Use as
%   grad = ft_sensorlocalization(cfg, comp)
% where the input comp structure is similar to that obtained by FT_COMPONENTANALYSIS
% with one spatial topography per coil.
%
% The input configuration structure can contain the following
%   cfg.grad          = initial specification of the magnetometer structure, see FT_DATATYPE_SENS
%   cfg.channel       = cell-array, selection of magnetometer channels, see FT_CHANNELSELECTION (default = 'all')
%   cfg.coilgeometry  = structure with the position and orientation of the current-generating coils
%   cfg.headmodel     = structure for the forward calculation of the magnetic field, see FT_PREPARE_HEADMODEL
%
% The headmodel can either be specified for HPI-like magnetic dipoles using
%   cfg.headmodel.type     = 'infinite';
% or for larger circular coils using
%   cfg.headmodel.type     = 'circularcoil';
%   cfg.headmodel.diameter = 1.0;
%
% The position and orientation of the field-generating coils is specified as
%   cfg.coilgeometry.coilpos = Nx3 array
%   cfg.coilgeometry.coilori = Nx3 array
% The position and orientation of the output senror array is specified in the
% coordinate system of the field-generating coils.
%
% To ensure consistent computations, the data, coilgeometry and grad structure must
% be specified in SI units, so meter for units of distance and Tesla for magnetic
% field strength.
%
% See also FT_SENSORPLACEMENT, FT_COMPONENTANALYSIS, FT_FREQANALYSIS

% Copyright (C) 2026, Robert Oostenveld
%
% This file is part of FieldTrip, see http://www.fieldtriptoolbox.org
% for the documentation and details.
%
%    FieldTrip is free software: you can redistribute it and/or modify
%    it under the terms of the GNU General Public License as published by
%    the Free Software Foundation, either version 3 of the License, or
%    (at your option) any later version.
%
%    FieldTrip is distributed in the hope that it will be useful,
%    but WITHOUT ANY WARRANTY; without even the implied warranty of
%    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
%    GNU General Public License for more details.
%
%    You should have received a copy of the GNU General Public License
%    along with FieldTrip. If not, see <http://www.gnu.org/licenses/>.
%
% $Id$

cleanup = onCleanup(@cleanupfun);

% these are used by the ft_preamble/ft_postamble function and scripts
ft_revision = '$Id$';
ft_nargin   = nargin;
ft_nargout  = nargout;

% do the general setup of the function
ft_defaults
ft_preamble init
ft_preamble debug
ft_preamble loadvar    comp
ft_preamble provenance comp

% ensure that the required options are present
cfg = ft_checkconfig(cfg, 'required', {'grad', 'headmodel', 'coilgeometry'});

if isfield(cfg, 'sourcemodel')
  defaultgridsearch = 'yes';
else
  defaultgridsearch = 'no';
end

% set the defaults
cfg.channel = ft_getopt(cfg, 'channel', 'all');
cfg.gridsearch = ft_getopt(cfg, 'gridsearch', defaultgridsearch);
cfg.nonlinear = ft_getopt(cfg, 'nonlinear', 'yes');

% get the initial magnetometer positions, read them from file if needed
grad = ft_fetch_sens(cfg);

% select the desired magnetometers
cfg.channel = ft_channelselection(cfg.channel, grad.label);
selgrad = match_str(grad.label, cfg.channel);
grad = select_grad(grad, selgrad);

% make the intersection of the data with the magnetometers
[selgrad, selcomp] = match_str(grad.label, comp.topolabel);
grad = select_grad(grad, selgrad);
comp.topo = comp.topo(selcomp,:);
comp.topolabel = comp.topolabel(selcomp,:);

% FIXME it would be interesting to implement this for gradiometers but also for
% magnetometers that are described by more than one integration point (i.e. coilaccuracy>1)
nchan = length(grad.label);
assert(isequal(sum(grad.tra,1), ones(1,nchan)), 'this only works for magnetometers');
assert(isequal(sum(grad.tra,2), ones(nchan,1)), 'this only works for magnetometers');

% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% in the subsequent code we will use the approach described in
% Pfeiffer C, Andersen LM, Lundqvist D, Hämäläinen M, Schneiderman JF, Oostenveld R. Localizing on-scalp MEG sensors using an array of magnetic dipole coils. PLoS One. 2018 May 10;13(5):e0191111. doi:10.1371/journal.pone.0191111.
% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

hpigrad = cfg.coilgeometry;
nhpi = size(hpigrad.coilpos,1);
if ~isfield(hpigrad, 'tra')
  hpigrad.tra = eye(nhpi);
end
if ~isfield(hpigrad, 'label')
  hpigrad.label = arrayfun(@num2str, 1:nhpi, 'UniformOutput', false)';
end

fittedcomp = [];
fittedcomp.topo = comp.topo'; % transposed
fittedcomp.topolabel = hpigrad.label;

% the fitted positions and orientations will be updated further down
fittedgrad = [];
fittedgrad.coilpos = grad.coilpos;
fittedgrad.coilori = grad.coilori;
fittedgrad.label   = grad.label;
fittedgrad.tra     = eye(nchan);

if istrue(cfg.gridsearch)
  % do a grid search, sequentially for all "timepoints" aka channels
  tmpcfg      = keepfields(cfg, {'sourcemodel', 'headmodel', 'mri', 'headshape', 'symmetry', 'smooth', 'threshold', 'spheremesh', 'inwardshift', 'xgrid' 'ygrid', 'zgrid', 'resolution', 'tight', 'warpmni', 'template', 'showcallinfo', 'trackcallinfo', 'trackusage', 'trackdatainfo', 'trackmeminfo', 'tracktimeinfo', 'checksize'});
  tmpcfg.grad = hpigrad;
  sourcemodel = ft_prepare_sourcemodel(tmpcfg);

  tmpcfg = keepfields(cfg, {'headmodel', 'dipfit'});
  tmpcfg.grad = hpigrad;
  tmpcfg.reducerank = 'no';
  tmpcfg.model = 'moving';
  tmpcfg.gridsearch = 'no';
  tmpcfg.dipfit.display = 'off';
  tmpcfg.feedback = 'off';
  tmpcfg.showcallinfo = 'no';
  tmpcfg.trackcallinfo = 'no';
  tmpcfg.trackusage = 'no';
  tmpcfg.trackdatainfo = 'no';
  tmpcfg.keepprevious = 'no';

  tmpcfg.gridsearch = 'yes';
  tmpcfg.nonlinear = 'no';

  % do a grid search for all sensors
  tmpcfg.sourcemodel = sourcemodel;
  fittedall = ft_dipolefitting(tmpcfg, fittedcomp);

  % update the output sensor array
  for i=1:nchan
    fittedgrad.coilpos(i,:) = fittedall.dip(i).pos;
    fittedgrad.coilori(i,:) = fittedall.dip(i).mom' ./ norm(fittedall.dip(i).mom);
  end
end % if gridsearch

if istrue(cfg.nonlinear)
  % the starting point consists of the template sensor positions, or the result from the gridsearch
  tmpcfg = keepfields(cfg, {'headmodel', 'dipfit'});
  tmpcfg.grad = hpigrad;
  tmpcfg.reducerank = 'no';
  tmpcfg.model = 'moving';
  tmpcfg.gridsearch = 'no';
  tmpcfg.dipfit.display = 'off';
  tmpcfg.feedback = 'off';
  tmpcfg.showcallinfo = 'no';
  tmpcfg.trackcallinfo = 'no';
  tmpcfg.trackusage = 'no';
  tmpcfg.trackdatainfo = 'no';
  tmpcfg.keepprevious = 'no';

  tmpcfg.gridsearch = 'no';
  tmpcfg.nonlinear = 'yes';

  % fit each of the sensors
  for i=1:nchan
    ft_info('fitting channel %d', i);
    % initial position either from the template or from the gridsearch
    tmpcfg.dip.pos = fittedgrad.coilpos(i,:);
    tmpcfg.component = i;

    % switch these off
    infostate = ft_info('query');
    ft_info('off');
    noticestate = ft_notice('query');
    ft_notice('off');

    % fit the sensors position and orientation
    fittedchan(i) = ft_dipolefitting(tmpcfg, fittedcomp);

    % revert these to the previous values
    ft_info(infostate);
    ft_notice(noticestate);
  end

  % update the output sensor array
  for i=1:nchan
    fittedgrad.coilpos(i,:) = fittedchan(i).dip.pos;
    fittedgrad.coilori(i,:) = fittedchan(i).dip.mom' / norm(fittedchan(i).dip.mom);
  end
end % if nonlinear

if isfield(hpigrad, 'coordsys')
  fittedgrad.coordsys = hpigrad.coordsys;
end

if isfield(hpigrad, 'unit')
  fittedgrad.unit = hpigrad.unit;
end

% rename the output variable
grad = fittedgrad;

% do the general cleanup and bookkeeping at the end of the function
ft_postamble debug
ft_postamble previous   comp
ft_postamble provenance grad
ft_postamble history    grad
ft_postamble savevar    grad

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% SUBFUNCTION
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function cleanupfun()
% ensure that these are switched back on, also when ctrl-c is pressed
ft_info on
ft_notice on