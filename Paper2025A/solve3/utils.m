classdef utils    
    methods (Static)
        
        %% 常量和初始状态定义
        function params = define_constants()
            params = struct();
            
            % 物理和模型常量
            params.g = 9.8;                 % 重力加速度
            params.R_SMOKE = 10.0;          % 烟幕球有效半径
            params.V_SINK = 3.0;            % 烟幕下沉速度
            params.T_ACTIVE_MAX = 20.0;     % 烟幕有效遮蔽时间
            params.V_DRONE_MIN = 70.0;      % 无人机最小速度
            params.V_DRONE_MAX = 140.0;     % 无人机最大速度
            params.V_MISSILE = 300.0;       % 导弹速度
            params.T_DROP_GAP_MIN = 1.0;    % 最小投放间隔
            params.T_DROP_MAX = 70.0;       % 最大投放时间
            
            % 目标信息
            params.Target.R = 7.0;          % 半径
            params.Target.Z_MIN = 0.0;      % 底面高度
            params.Target.Z_MAX = 10.0;     % 顶面高度
            params.Target.CenterXY = [0.0, 200.0]; % 圆心XY坐标
            
            % 导弹初始位置
            params.Missiles.M0 = [ 20000.0,     0.0, 2000.0;
                                   19000.0,   600.0, 2100.0;
                                   18000.0,  -600.0, 1900.0 ];
            % 导弹飞行方向
            params.Missiles.U = -params.Missiles.M0 ./ vecnorm(params.Missiles.M0, 2, 2);
            
            % 无人机初始信息
            Drones = struct([]);
            Drones(1).name = 'FY1'; Drones(1).P0 = [17800.0,     0.0, 1800.0];
            Drones(2).name = 'FY2'; Drones(2).P0 = [12000.0,  1400.0, 1400.0];
            Drones(3).name = 'FY3'; Drones(3).P0 = [ 6000.0, -3000.0,  700.0];
            Drones(4).name = 'FY4'; Drones(4).P0 = [11000.0,  2000.0, 1800.0];
            Drones(5).name = 'FY5'; Drones(5).P0 = [13000.0, -2000.0, 1300.0];
            
            % 计算每架无人机的引信时间上限
            for i = 1:numel(Drones)
                Drones(i).XY0 = Drones(i).P0(1:2);
                Drones(i).Z0 = Drones(i).P0(3);
                Drones(i).T_FUSE_MAX = sqrt(2 * Drones(i).Z0 / params.g) - 1e-6;
            end
            params.Drones = Drones;
            
            % 求解器配置
            params.USE_PARFOR_POINTS = true; % 是否在遮蔽计算中并行化16个采样点
            params.DT_EVAL = 0.02;           % 优化过程中的评估时间步长
            params.DT_EXPORT = 0.001;        % 最终结果导出的精细时间步长
            
            % 预计算目标采样点
            params.Target.FacePoints = utils.get_cylinder_face_samples(8, ...
                params.Target.CenterXY, params.Target.R, params.Target.Z_MIN, params.Target.Z_MAX);
        end
        
        %% 运动学、几何与辅助函数
        
        function P = get_missile_pos(missile_idx, t, params)
            t = t(:);
            P = params.Missiles.M0(missile_idx, :) + params.V_MISSILE * (t .* params.Missiles.U(missile_idx, :));
        end
        
        function pts = get_cylinder_face_samples(n, center_xy, R, z_min, z_max)
            angs = linspace(0, 2*pi, n+1); angs(end) = [];
            pts = zeros(2*n, 3);
            for i = 1:n
                x = center_xy(1) + R * cos(angs(i)); y = center_xy(2) + R * sin(angs(i));
                pts(i, :) = [x, y, z_min]; pts(i+n, :) = [x, y, z_max];
            end
        end
        
        function S_star = get_closest_point_on_cylinder(P, params)
            x=P(1); y=P(2); z=P(3); wx=x-params.Target.CenterXY(1); wy=y-params.Target.CenterXY(2); rxy=hypot(wx,wy);
            if rxy<1e-12, lat_x=params.Target.CenterXY(1)+params.Target.R; lat_y=params.Target.CenterXY(2);
            else, lat_x=params.Target.CenterXY(1)+(wx/rxy)*params.Target.R; lat_y=params.Target.CenterXY(2)+(wy/rxy)*params.Target.R; end
            lat_z=min(params.Target.Z_MAX,max(params.Target.Z_MIN,z)); P_lat=[lat_x,lat_y,lat_z];
            if rxy<=params.Target.R, cap_x=x; cap_y=y;
            else, cap_x=params.Target.CenterXY(1)+(wx/rxy)*params.Target.R; cap_y=params.Target.CenterXY(2)+(wy/rxy)*params.Target.R; end
            P_top=[cap_x,cap_y,params.Target.Z_MAX]; P_bot=[cap_x,cap_y,params.Target.Z_MIN];
            d_lat=norm(P-P_lat); d_top=norm(P-P_top); d_bot=norm(P-P_bot);
            if d_lat<=d_top && d_lat<=d_bot, S_star=P_lat; elseif d_top<=d_bot, S_star=P_top; else, S_star=P_bot; end
        end

        function [a,b,c] = enforce_sorted_times(a,b,c, TMAX, gap)
            a = max(0.0, min(a, TMAX - 2*gap));
            b = max(a + gap, min(b, TMAX - gap));
            c = max(b + gap, min(c, TMAX));
        end
        
        %% 遮蔽模型
        function margin = calculate_occlusion_margin(ts, P_act_xy, z_act, t_act, missile_idx, params)
            T = numel(ts);
            Missile_pos = utils.get_missile_pos(missile_idx, ts, params);
            Smoke_pos = [P_act_xy(1)*ones(T,1), P_act_xy(2)*ones(T,1), z_act - params.V_SINK*(ts(:)-t_act)];
            K = size(params.Target.FacePoints, 1);
            max_dist = -inf(T, 1);
            if params.USE_PARFOR_POINTS && ~isempty(gcp('nocreate'))
                D = -inf(T, K);
                parfor k = 1:K
                    S=params.Target.FacePoints(k,:); AB=bsxfun(@minus,S,Missile_pos); AP=Smoke_pos-Missile_pos;
                    ab2=sum(AB.^2,2); dotp=sum(AP.*AB,2); tau=max(0,min(1,dotp./max(ab2,eps)));
                    closest=Missile_pos+AB.*tau; d=sqrt(sum((Smoke_pos-closest).^2,2)); D(:,k)=d;
                end
                max_dist = max(D, [], 2);
            else
                for k=1:K, S=params.Target.FacePoints(k,:); AB=bsxfun(@minus,S,Missile_pos); AP=Smoke_pos-Missile_pos;
                    ab2=sum(AB.^2,2); dotp=sum(AP.*AB,2); tau=max(0,min(1,dotp./max(ab2,eps)));
                    closest=Missile_pos+AB.*tau; d=sqrt(sum((Smoke_pos-closest).^2,2)); max_dist=max(max_dist,d); end
            end
            margin = max_dist - params.R_SMOKE;
        end
        
        function tc = refine_zero_crossing(t0, t1, f0, f1, P_act_xy, z_act, t_act, missile_idx, params)
            a=t0; b=t1; fa=f0;
            for k=1:25, m=0.5*(a+b); fm=utils.calculate_occlusion_margin(m,P_act_xy,z_act,t_act,missile_idx,params);
                if fa*fm<=0, b=m; else, a=m; fa=fm; end
                if (b-a)<=1e-4, break; end
            end
            tc = 0.5*(a+b);
        end
        
        function intervals = get_single_smoke_intervals(drone, theta, v, t_drop, t_fuse, missile_idx, params, dt)
            if ~(v>=params.V_DRONE_MIN && v<=params.V_DRONE_MAX) || t_drop<0 || ~(t_fuse>=0.05 && t_fuse<=drone.T_FUSE_MAX)
                intervals=zeros(0,2); return; end
            t_act=t_drop+t_fuse; z_act=drone.Z0-0.5*params.g*(t_fuse^2);
            if z_act<=1e-9, intervals=zeros(0,2); return; end
            u=[cos(theta),sin(theta)]; P_act_xy=drone.XY0+v*t_act*u;
            t_end=t_act+min(params.T_ACTIVE_MAX,z_act/params.V_SINK);
            if t_end<=t_act, intervals=zeros(0,2); return; end
            
            ts1=(t_act:dt:t_end)';
            if numel(ts1)>=2, mids=ts1(1:end-1)+0.5*diff(ts1); ts=sort([ts1;mids(:)]); else, ts=ts1; end
            if isempty(ts), intervals=zeros(0,2); return; end
            
            margins=utils.calculate_occlusion_margin(ts,P_act_xy,z_act,t_act,missile_idx,params);
            intervals=zeros(0,2); is_inside=(margins(1)<=0);
            if is_inside, start_t=ts(1); else, start_t=[]; end
            for i=1:numel(ts)-1
                m0=margins(i); m1=margins(i+1); t0=ts(i); t1=ts(i+1);
                if m0>0 && m1<=0, tc=utils.refine_zero_crossing(t0,t1,m0,m1,P_act_xy,z_act,t_act,missile_idx,params);
                    start_t=tc; is_inside=true;
                elseif m0<=0 && m1>0, tc=utils.refine_zero_crossing(t0,t1,m0,m1,P_act_xy,z_act,t_act,missile_idx,params);
                    intervals(end+1,:)=[start_t,tc]; is_inside=false; %#ok<AGROW>
                end
            end
            if is_inside && ~isempty(start_t), intervals(end+1,:)=[start_t,ts(end)]; end %#ok<AGROW>
            if ~isempty(intervals), durations=intervals(:,2)-intervals(:,1); intervals=intervals(durations>=1e-3,:); end
        end
        
        %% 区间运算与构造性种子
        function merged = merge_intervals(list_of_ivs)
            all_ivs=vertcat(list_of_ivs{:}); if isempty(all_ivs), merged=zeros(0,2); return; end
            all_ivs=sortrows(all_ivs,1); merged=all_ivs(1,:);
            for i=2:size(all_ivs,1), current_iv=all_ivs(i,:); last_merged=merged(end,:);
                if current_iv(1)<=last_merged(2)+1e-9, merged(end,2)=max(last_merged(2),current_iv(2));
                else, merged(end+1,:)=current_iv; end %#ok<AGROW>
            end
        end

        function x = seed_single_for_laser(drone, missile_idx, params)
            best_total=-inf; best=[]; t_grid=linspace(6.0,70.0,56);
            fuse_list=[0.3,0.5,0.8,1.2,1.8,2.5,3.5,5.0,7.0,10.0,14.0,16.0,18.0];
            for t_act=t_grid
                L=utils.get_missile_pos(missile_idx,t_act,params); S_star=utils.get_closest_point_on_cylinder(L,params);
                A=L; B=S_star; dz=B(3)-A(3);
                for t_fuse=fuse_list
                    if t_fuse>drone.T_FUSE_MAX, continue; end
                    z_act=drone.Z0-0.5*params.g*t_fuse^2;
                    if z_act<=0 || abs(dz)<1e-9, continue; end
                    s=(z_act-A(3))/dz; if s<0 || s>1, continue; end
                    Q=A+s*(B-A); Pxy=Q(1:2); delta=Pxy-drone.XY0; dist=norm(delta);
                    if t_act<=0, continue; end
                    v_req=dist/t_act;
                    if v_req>=params.V_DRONE_MIN && v_req<=params.V_DRONE_MAX
                        theta_c=atan2(delta(2),delta(1)); t_drop_c=t_act-t_fuse;
                        iv=utils.get_single_smoke_intervals(drone,theta_c,v_req,t_drop_c,t_fuse,missile_idx,params,0.02);
                        total=sum(iv(:,2)-iv(:,1));
                        if total>best_total, best_total=total; best=[theta_c,v_req,t_drop_c,t_fuse]; end
                    end
                end
            end
            if isempty(best)
                theta=atan2(200.0-drone.XY0(2),0.0-drone.XY0(1)); v=120.0;
                td=[2.0,4.0,6.0]; fu=min(1.0,drone.T_FUSE_MAX)*[1,1,1];
            else
                theta=best(1); v=best(2); td=[best(3),best(3)+2.0,best(3)+4.0];
                fu=min(best(4),drone.T_FUSE_MAX)*[1,1,1];
            end
            [td(1),td(2),td(3)]=utils.enforce_sorted_times(td(1),td(2),td(3),params.T_DROP_MAX,params.T_DROP_GAP_MIN);
            x=[theta,v,td(1),min(fu(1),drone.T_FUSE_MAX),td(2),min(fu(2),drone.T_FUSE_MAX),td(3),min(fu(3),drone.T_FUSE_MAX)];
        end
        
        %% JADE 优化算法
        function [pop, fit, muF, muCR, archive] = jade_init(BOUNDS, NP, obj_fun, use_parfor)
            D=size(BOUNDS,1); pop=zeros(NP,D);
            for j=1:D, pop(:,j)=BOUNDS(j,1)+rand(NP,1)*(BOUNDS(j,2)-BOUNDS(j,1)); end
            fit=zeros(NP,1);
            if use_parfor && ~isempty(gcp('nocreate')), parfor i=1:NP, fit(i)=obj_fun(pop(i,:)); end
            else, for i=1:NP, fit(i)=obj_fun(pop(i,:)); end, end
            muF=0.7; muCR=0.6; archive=zeros(0,D);
        end
        
        function [pop, fit, muF, muCR, archive] = jade_ask(pop, fit, muF, muCR, archive, BOUNDS, obj_fun, use_parfor)
            [N,D]=size(pop); p=0.2; c=0.1; [~,idx_sorted]=sort(fit,'descend'); pbest_cut=max(2,ceil(p*N));
            trials=zeros(N,D); meta=zeros(N,3);
            for i=1:N
                Fi=utils.sample_cauchy(muF,0.1); Fi=min(Fi,1.0); CRi=min(1.0,max(0.0,muCR+0.1*randn()));
                p_idx=idx_sorted(randi(pbest_cut)); r1=utils.randi_except(N,[i,p_idx]);
                if ~isempty(archive) && rand<0.5, r2_vec=archive(randi(size(archive,1)),:);
                else, r2=utils.randi_except(N,[i,p_idx,r1]); r2_vec=pop(r2,:); end
                vi=pop(i,:)+Fi*(pop(p_idx,:)-pop(i,:))+Fi*(pop(r1,:)-r2_vec);
                ui=pop(i,:); jrand=randi(D);
                for j=1:D, if rand<CRi||j==jrand, ui(j)=vi(j); end, end
                trials(i,:)=utils.clamp_bounds(ui,BOUNDS); meta(i,:)=[Fi,CRi,jrand];
            end
            fvals=zeros(N,1);
            if use_parfor && ~isempty(gcp('nocreate')), parfor i=1:N, fvals(i)=obj_fun(trials(i,:)); end
            else, for i=1:N, fvals(i)=obj_fun(trials(i,:)); end, end
            F_list=[]; CR_list=[];
            for i=1:N
                if fvals(i)>=fit(i), archive(end+1,:)=pop(i,:); pop(i,:)=trials(i,:); fit(i)=fvals(i);
                    F_list(end+1)=meta(i,1); CR_list(end+1)=meta(i,2); end %#ok<AGROW>
            end
            if size(archive,1)>N, archive=archive(randperm(size(archive,1),N),:); end
            if ~isempty(F_list), F_arr=F_list(:); muF_new=sum(F_arr.^2)/max(sum(F_arr),eps);
                muF=(1-c)*muF+c*muF_new; muCR=(1-c)*muCR+c*mean(CR_list); end
        end
        
        function Fi = sample_cauchy(mu, scale), Fi=-1; while Fi<=0, Fi=mu+scale*tan(pi*(rand-0.5)); end, end
        function r = randi_except(n, exclude), cand=randi(n); while any(cand==exclude), cand=randi(n); end; r=cand; end
        function x = clamp_bounds(x, BOUNDS), for j=1:numel(x), x(j)=min(BOUNDS(j,2),max(BOUNDS(j,1),x(j))); end, end
        
        %% Excel 结果导出
        function export_result3(filename, results, params)
            headers = {'无人机编号', '无人机运动方向(度)', '无人机运动速度(m/s)', '烟幕干扰弹编号', ...
                       '烟幕干扰弹投放点的x坐标(m)', '烟幕干扰弹投放点的y坐标(m)', '烟幕干扰弹投放点的z坐标(m)', ...
                       '烟幕干扰弹起爆点的x坐标(m)', '烟幕干扰弹起爆点的y坐标(m)', '烟幕干扰弹起爆点的z坐标(m)', ...
                       '有效干扰时长(s)', '干扰的导弹编号'};
            all_data = {};
            for task_idx = 1:numel(results)
                task = results{task_idx};
                for drone_idx_in_task = 1:numel(task.drones)
                    drone = task.drones(drone_idx_in_task);
                    x_drone = task.x_drone{drone_idx_in_task};
                    theta = x_drone.theta; v = x_drone.v; td = x_drone.td; tf = x_drone.tf;
                    u = [cos(theta), sin(theta)]; theta_deg_360 = mod(rad2deg(theta), 360);
                    for g = 1:3
                        t_drop=td(g); t_fuse=tf(g); t_act=t_drop+t_fuse; z_act=max(0,drone.Z0-0.5*params.g*t_fuse^2);
                        P_drop=[drone.XY0+v*t_drop*u,drone.Z0]; P_act=[drone.XY0+v*t_act*u,z_act];
                        iv=utils.get_single_smoke_intervals(drone,theta,v,t_drop,t_fuse,task.missile_idx,params,params.DT_EXPORT);
                        duration=sum(iv(:,2)-iv(:,1));
                        row={drone.name,theta_deg_360,v,g,P_drop(1),P_drop(2),P_drop(3),P_act(1),P_act(2),P_act(3),duration,sprintf('M%d',task.missile_idx)};
                        all_data=[all_data;row]; %#ok<AGROW>
                    end
                end
            end
            writecell([headers; all_data], filename);
            fprintf('结果已保存到 %s\n', filename);
        end
        
            function export_problem3_format(filename, x_solution, drone, params)
            headers = {'无人机运动方向', '无人机运动速度(m/s)', '烟幕干扰弹编号', ...
                       '烟幕干扰弹投放点的x坐标(m)', '烟幕干扰弹投放点的y坐标(m)', '烟幕干扰弹投放点的z坐标(m)', ...
                       '烟幕干扰弹起爆点的x坐标(m)', '烟幕干扰弹起爆点的y坐标(m)', '烟幕干扰弹起爆点的z坐标(m)', ...
                       '有效干扰时长(s)'};

            theta = x_solution(1);
            v = x_solution(2);
            t1 = x_solution(3);
            d12 = x_solution(4);
            d23 = x_solution(5);
            tf = [x_solution(6), x_solution(7), x_solution(8)];

            td = [t1, t1 + d12, t1 + d12 + d23];
            
            all_data = cell(3, numel(headers));
            
            u = [cos(theta), sin(theta)];
            theta_deg_360 = mod(rad2deg(theta), 360);
            
            for g = 1:3
                t_drop = td(g);
                t_fuse = tf(g);
                t_act = t_drop + t_fuse;
                z_act = max(0, drone.Z0 - 0.5 * params.g * t_fuse^2);

                P_drop = [drone.XY0 + v * t_drop * u, drone.Z0];
                P_act = [drone.XY0 + v * t_act * u, z_act];
                
                iv = utils.get_single_smoke_intervals(drone, theta, v, t_drop, t_fuse, 1, params, params.DT_EXPORT);
                duration = sum(iv(:, 2) - iv(:, 1));

                all_data(g, :) = {theta_deg_360, v, g, ...
                                  P_drop(1), P_drop(2), P_drop(3), ...
                                  P_act(1), P_act(2), P_act(3), ...
                                  duration};
            end
                        writecell([headers; all_data], filename);
            fprintf('结果已根据图片格式保存到 %s\n', filename);
        end
    end
end