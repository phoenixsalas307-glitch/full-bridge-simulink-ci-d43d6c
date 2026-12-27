function run_full_bridge
% Build and test a bipolar, resistive-load MOSFET full bridge.
out = fullfile(fileparts(mfilename('fullpath')), 'simulink_results');
if ~isfolder(out), mkdir(out); end
mdl = 'mosfet_full_bridge_r';
if bdIsLoaded(mdl), close_system(mdl, 0); end
load_system('simulink');
new_system(mdl);
cleanup = onCleanup(@() close_system(mdl, 0));

Ts = 0.5e-6; T = 1e-3; td = 2e-6;
period = round(T/Ts); dead = round(td/Ts);
Ud = 100; R = 33.04; Ron = 0.04;
ws = get_param(mdl,'ModelWorkspace');
assignin(ws,'Ud',Ud); assignin(ws,'R',R); assignin(ws,'Ron',Ron);
set_param(mdl,'SolverType','Fixed-step','Solver','FixedStepDiscrete', ...
    'FixedStep',num2str(Ts),'StopTime','0.02','ReturnWorkspaceOutputs','on');

names = {'Gate Q1 Q4','Gate Q2 Q3'};
for k = 1:2
    y = 80+104*(k-1);
    block(mdl,'Sources/Pulse Generator',names{k},[42 y 118 y+40], ...
        'PulseType','Sample based','Amplitude','1','Period',num2str(period), ...
        'PulseWidth',num2str(period/2-dead), ...
        'PhaseDelay',num2str(dead+(k-1)*period/2),'SampleTime',num2str(Ts));
end
block(mdl,'Math Operations/Sum','Bridge polarity',[185 119 224 172],'Inputs','+-');
block(mdl,'Math Operations/Gain','Current i_o',[282 119 392 172],'Gain','Ud/(R+2*Ron)');
block(mdl,'Math Operations/Gain','Load voltage u_o',[449 54 533 93],'Gain','R');
block(mdl,'Math Operations/Product','Load power p_o',[568 119 607 168],'Inputs','**');
block(mdl,'Signal Routing/Mux','Signals',[679 46 689 251],'Inputs','5');
block(mdl,'Sinks/Scope','Scope',[767 104 815 141]);
block(mdl,'Sinks/To Workspace','Waveform log',[749 183 841 222], ...
    'VariableName','wave','SaveFormat','Structure With Time');

wire(mdl,'Gate Q1 Q4/1','Bridge polarity/1');
wire(mdl,'Gate Q2 Q3/1','Bridge polarity/2');
wire(mdl,'Bridge polarity/1','Current i_o/1');
wire(mdl,'Current i_o/1','Load voltage u_o/1');
wire(mdl,'Load voltage u_o/1','Load power p_o/1');
wire(mdl,'Current i_o/1','Load power p_o/2');
sources = {'Gate Q1 Q4','Gate Q2 Q3','Load voltage u_o','Current i_o','Load power p_o'};
for k = 1:numel(sources)
    wire(mdl,[sources{k} '/1'],sprintf('Signals/%d',k));
end
wire(mdl,'Signals/1','Scope/1');
wire(mdl,'Signals/1','Waveform log/1');
save_system(mdl,fullfile(out,[mdl '.slx']));

capturing = ~isempty(getenv('SIMULINK_CAPTURE_HELPER'));
if capturing
    open_system(mdl);
    set_param(mdl,'Location',[72 75 1360 800],'ZoomFactor','FitSystem');
    capture(mdl,fullfile(out,'model_window.png'));
end
drawCircuit(out,capturing);

caseNames = {'nominal','ideal','high_rds'};
resistances = [Ron 0 2*Ron];
data = zeros(numel(caseNames),8);
for k = 1:numel(caseNames)
    assignin(ws,'Ron',resistances(k));
    result = sim(mdl);
    wave = result.get('wave');
    t = wave.time(:); sig = wave.signals.values;
    n = size(sig,1); ix = n-10*period:n-1;
    assert(numel(t)==n && n>=10*period+1 && size(sig,2)==5);
    gates = sig(:,1:2);
    assert(all(sum(gates,2)<=1),'Gate overlap');
    rise = find(diff(gates(:,1))>0)+1;
    freq = 1/mean(diff(t(rise)));
    deadPerTransition = sum(sum(gates(ix,:),2)==0)*Ts/20;
    assert(abs(freq-1/T)<1e-6 && abs(deadPerTransition-td)<Ts/10);
    u = sig(ix,3); i = sig(ix,4); p = sig(ix,5);
    assert(all(abs(p-u.*i)<1e-9) && all(p>=0));
    data(k,:) = [resistances(k),max(u),sqrt(mean(u.^2)),sqrt(mean(i.^2)), ...
        mean(p),freq,deadPerTransition*1e6,max(abs(i))];
    if k==1
        assert(abs(mean(p)-300)<0.05);
        writetable(array2table([t(ix),sig(ix,:)],'VariableNames', ...
            {'t_s','g14','g23','u_V','i_A','p_W'}),fullfile(out,'nominal_samples.csv'));
        if capturing
            graph(out,t,sig,n-2*period:n,'nominal_window','Nominal output',data(k,5),false);
            edge = n-3*period/2;
            graph(out,t,sig,edge-12:edge+24,'dead_time_window','Dead time',data(k,5),true);
        end
    elseif k==3 && capturing
        graph(out,t,sig,n-2*period:n,'high_rds_window','Increased on-resistance',data(k,5),false);
    end
end
summary = array2table(data,'VariableNames',{'Ron_ohm','Upeak_V','Urms_V', ...
    'Irms_A','Pavg_W','Frequency_Hz','Dead_us','Ipeak_A'});
summary = addvars(summary,string(caseNames(:)),'Before',1,'NewVariableNames','Case');
writetable(summary,fullfile(out,'summary.csv'));
assignin(ws,'Ron',Ron);
save_system(mdl);
disp(summary);
end

function graph(out,t,y,ix,file,caption,p,zoomed)
name = ['MATLAB - Full bridge - ' caption];
f = figure('Name',name,'NumberTitle','off','Color','w', ...
    'Position',[80 100 1110 715],'Visible','on');
clean = onCleanup(@() close(f));
tiles = tiledlayout(f,4,1,'TileSpacing','compact','Padding','compact');
if zoomed
    tx = (t(ix)-t(ix(13)))*1e6;
    units = 'Time from polarity change (microseconds)';
else
    tx = (t(ix)-t(ix(1)))*1e3;
    units = 'Time within last two cycles (ms)';
end
title(tiles,sprintf('%s  |  Average load power %.3f W',caption,p));
labels = {'Gate state','u_o (V)','i_o (A)','p_o (W)'};
for k = 1:4
    ax = nexttile(tiles);
    if k==1
        stairs(ax,tx,y(ix,1),'LineWidth',1.45); hold(ax,'on');
        stairs(ax,tx,y(ix,2),'--','LineWidth',1.45);
        legend(ax,{'Q1 / Q4','Q2 / Q3'},'Location','eastoutside');
        ylim(ax,[-0.15 1.2]);
    else
        stairs(ax,tx,y(ix,k+1),'LineWidth',1.45);
    end
    if zoomed
        xline(ax,0,':','Color',[.3 .3 .3]); xline(ax,2,':','Color',[.3 .3 .3]);
    end
    ylabel(ax,labels{k}); grid(ax,'on'); xlim(ax,[tx(1) tx(end)]);
end
xlabel(tiles,units);
capture(name,fullfile(out,[file '.png']));
end

function drawCircuit(out,visible)
if ~visible, return; end
name = 'MATLAB - MOSFET full bridge circuit';
f = figure('Name',name,'NumberTitle','off','Color','w', ...
    'Position',[105 150 1030 605],'Visible','on');
clean = onCleanup(@() close(f));
ax = axes(f,'Position',[.06 .07 .88 .84]);
hold(ax,'on'); axis(ax,'equal'); axis(ax,[-1 11.1 -.65 6.65]); axis(ax,'off');
title(ax,'Single-phase MOSFET full bridge','FontSize',17,'FontWeight','bold');
color = [0.10 0.15 0.22];
draw = @(x,y) plot(ax,x,y,'Color',color,'LineWidth',2);
lab = @(x,y,s) text(ax,x,y,s,'Color',color,'FontSize',13,'Interpreter','tex');
draw([0 9],[6 6]); draw([0 9],[0 0]);
draw([0 0],[6 3.56]); draw([0 0],[2.44 0]);
th = linspace(0,2*pi,120); draw(.56*cos(th),3+.56*sin(th));
lab(-.12,3.26,'+'); lab(-.1,2.77,'-'); lab(.73,3.15,'U_d = 100 V');
for x = [3.3 8.8]
    draw([x x],[6 4.96]); draw([x x],[4.04 1.96]); draw([x x],[1.04 0]);
    for y = [4.5 1.5]
        % Drain (top), source (bottom), gate (left), intrinsic diode (right).
        draw([x x-.2 x-.2],[y+.46 y+.46 y+.28]);
        draw([x-.2 x-.2 x],[y-.29 y-.46 y-.46]);
        draw([x-.2 x-.2],[y+.31 y+.13]);
        draw([x-.2 x-.2],[y+.08 y-.08]);
        draw([x-.2 x-.2],[y-.13 y-.32]);
        draw([x-.38 x-.38],[y-.30 y+.30]);
        draw([x-.75 x-.38],[y y]);
        xd=x+.35;
        draw([x xd xd],[y+.46 y+.46 y+.13]);
        draw([x xd xd],[y-.46 y-.46 y-.14]);
        draw(xd+[-.13 .13],[y+.13 y+.13]);
        draw(xd+[-.13 .13 0 -.13],y+[-.14 -.14 .11 -.14]);
    end
end
lab(2.04,4.5,'Q_1'); lab(2.04,1.5,'Q_2');
lab(7.53,4.5,'Q_3'); lab(7.53,1.5,'Q_4');
draw([3.3 4.8],[3 3]); draw([7.3 8.8],[3 3]);
draw([4.8 4.8 7.3 7.3 4.8],[2.76 3.24 3.24 2.76 2.76]);
lab(4.99,3.58,'R = 33.04 \Omega'); lab(3.05,2.52,'A'); lab(8.94,2.99,'B');
lab(5.03,2.48,'+   u_{AB}   -'); lab(9.18,6,'P'); lab(9.18,0,'N');
plot(ax,[0 3.3 8.8 0 3.3 8.8 3.3 8.8],[6 6 6 0 0 0 3 3],'.', ...
    'MarkerSize',20,'Color',color);
capture(name,fullfile(out,'circuit_window.png'));
end

function capture(titleText,filename)
drawnow; pause(0.75);
helper = getenv('SIMULINK_CAPTURE_HELPER');
[status, message] = system(sprintf('bash "%s" "%s" "%s"',helper,titleText,filename));
assert(status==0,'Application screenshot failed: %s',message);
end

function block(mdl,src,name,position,varargin)
add_block(['simulink/' src],[mdl '/' name],'Position',position,varargin{:});
end

function wire(mdl,src,dst)
add_line(mdl,src,dst,'autorouting','on');
end
