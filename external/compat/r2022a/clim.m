function varargout = clim(varargin)
    %CLIM R2022a clim stand-in for older MATLAB: caxis takes the same arguments.
    [varargout{1:nargout}] = caxis(varargin{:});
end
