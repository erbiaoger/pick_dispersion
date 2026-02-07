function getxy(action)
%
%   GETXY : Get from the current axes, a pair of points [ x, y ], by
%           pointing and clicking. Accurate pointing is facilitated by a
%           streaming display at the bottom of the figure, of the current
%           pointer position (coordinates) in data units. The display is
%           set up by "getxy" and is erased as  soon as it exits returns.
%       ==> Also returns the number of mouse button pressed.
%
%   Usage : getxy('begin');
%
%  Inputs :
%  action : Keyword determining the runtime behaviour of "getxy".
%           ==> This is a multiple-entry recursive program. Each entry is
%               activated by a keyword. The keywords are pre-programmed.
%               The only option available (and permisible) to the a user is
%               action = 'begin', which initializes the program, setting up
%               its interfaces on the current axes.
%
% Outputs : None. The routine communicates its runtime parameters and the
%           results to the caller (driver) function "getpoint.m" (or any
%           other caller function thereof), via global variables. These
%           variables are:
%           xypoint : [1 x 2] vector with the x, y coordinates of the
%                     clicked point in data units.
%           button  : The mouse button pressed: 1 = LEFT   button
%                                               2 = MIDDLE button
%                                               3 = RIGHT  button
%        xstr, ystr : Respectively strings indicating the physical units of
%                     the X- and Y- coordinates of the data plotted in the
%                     current axes, e.g. 'meters', 'nanoseconds', etc.
%
%  Author : Andreas Tzanis
%           Department of Geophysics,
%           University of Athens
%           atzanis@geol.uoa.gr
%
% Copyright (C) 2005, Andreas Tzanis. All rights reserved.
%
global xypoint xstr ystr buttonpressed
%%% Setup the stage for grabbing a point from the axes
if strcmp(action,'begin'),
    uicontrol('style','edit','tag','newx','parent',gcf,...
        'units','normalized','string','X-COORDINATES' ,...
        'position',[0.05 0.01 0.3 0.05],'horizontalal','center',...
        'fontsize',9);
    uicontrol('style','edit','tag','newy','parent',gcf,...
        'units','normalized','string','Y-COORDINATES' ,...
        'position',[0.65 0.01 0.3 0.05],'horizontalal','center',...
        'fontsize',9);
    set(gcf,'Backingstore','off',...
        'WindowButtonMotionFcn','getxy(''motion'');',...
        'WindowButtonDownFcn', ...
        'getxy(''down'');');
    % Interrupt execution of the caller function until getxy exits
    % gracefully
    waitfor(findobj('tag','newx'))
end

if strcmp(action,'motion'),
    
    xl = get(gca,'xlim');               % x-axis limits
    yl = get(gca,'ylim');               % y-axis limits
    cp = get(gca,'currentpoint');
    cx = cp(1,1);
    cy = cp(1,2);
    online = cy > yl(1) && cy < yl(2) && cx > xl(1) && cx < xl(2) ;
    if online,
        set(gcf,'Pointer','crosshair');
        str = ['X = ' num2str(cx) xstr];
        set(findobj('tag','newx'),'string',str)
        str = ['Y = ' num2str(cy) ystr];
        set(findobj('tag','newy'),'string',str)
    elseif ~online,
        set(gcf,'Pointer','arrow');
        set(findobj('tag','newx'),'string','Out of range' )
        set(findobj('tag','newy'),'string','Out of range' )
    end
end

if strcmp(action,'down'),
    %%% Left mouse button clicked: Set a point
    cp = get(gca ,'currentpoint');       % Get coordinates
    xypoint = [ cp(1,1) cp(1,2) ];
    if strcmp(get(gcf,'selectiontype'),'normal'),
        buttonpressed = 1;
    elseif strcmp(get(gcf,'selectiontype'),'alt'),
        buttonpressed = 3;
    elseif strcmp(get(gcf,'selectiontype'),'extend'),
        buttonpressed = 2;
    end
    set(gcf,'Backingstore','off','WindowButtonMotionFcn','');
    set(gcf,'WindowButtonDownFcn', '');
    set(gcf,'pointer','arrow')
    delete(findobj('tag','newx'))
    delete(findobj('tag','newy'))
end
% end
return
%%% End function GETXY
