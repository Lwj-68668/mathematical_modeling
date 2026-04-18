import math, random, numpy as np
from math import sqrt, cos, sin, pi, asin, atan2

# ==============================================================================
# SECTION 1: CONSTANTS AND GEOMETRY SETUP
# ==============================================================================

# --- Physical Constants ---
g = 9.8
R_smoke = 10.0
cloud_descent = 3.0
cloud_active = 20.0

# --- Kinematic Constants ---
SPEED_MISSILE = 300.0
M0 = np.array([20000.0, 0.0, 2000.0])
F0 = np.array([17800.0, 0.0, 1800.0])
UAV_Z = F0[2] # Unmanned Aerial Vehicle's constant altitude

# --- Target Cylinder Definition ---
TARGET_RADIUS = 7.0
TARGET_HEIGHT = 10.0
TARGET_BASE_CENTER = np.array([0.0, 200.0, 0.0])

# --- Pre-calculated Missile Trajectory ---
# Missile flies directly towards the origin (0,0,0)
to_origin = -M0
norm_to_origin = np.linalg.norm(to_origin)
u_m = to_origin / norm_to_origin
v_m = u_m * SPEED_MISSILE

def M_pos(t):
    """Missile position at time t."""
    return M0 + v_m * t

# ==============================================================================
# SECTION 2: THE ACCURATE PHYSICS AND RAY-TRACING MODEL
# (Adapted from your high-precision simulation code)
# ==============================================================================

def get_sample_points(missile_pos, n_per_cap=8):
    """
    Generates 16 sample points on the target cylinder's rims,
    dynamically oriented towards the missile for maximum accuracy.
    """
    mx, my, _ = missile_pos
    cx, cy, cz = TARGET_BASE_CENTER
    
    # Angle from target center to missile
    theta0 = atan2(my - cy, mx - cx)
    
    pts = []
    for k in range(n_per_cap):
        th = theta0 + 2 * pi * k / n_per_cap
        x = cx + TARGET_RADIUS * cos(th)
        y = cy + TARGET_RADIUS * sin(th)
        pts.append(np.array([x, y, cz])) # Bottom rim point
        pts.append(np.array([x, y, cz + TARGET_HEIGHT])) # Top rim point
    return pts

def sphere_ray_intersection(ray_origin, ray_dir, sphere_center, sphere_radius):
    """
    Calculates the distance from ray origin to first intersection with a sphere.
    Returns distance 's' or None if no intersection.
    """
    oc = ray_origin - sphere_center
    b = 2.0 * np.dot(ray_dir, oc)
    c = np.dot(oc, oc) - sphere_radius**2
    delta = b*b - 4.0*c
    if delta < 0:
        return None
    sqrt_delta = sqrt(delta)
    s1 = (-b - sqrt_delta) / 2.0
    if s1 >= 1e-9: # If first intersection is in front of the ray
        return s1
    s2 = (-b + sqrt_delta) / 2.0
    if s2 >= 1e-9: # If ray starts inside the sphere
        return s2
    return None

def calculate_blocking_time(theta, v, t_drop, t_fuse, dt, refine):
    """
    This is the core OBJECTIVE FUNCTION.
    It calculates the total obscuration time for a given strategy
    using the precise ray-tracing model. The precision is controlled
    by dt and refine parameters.
    """
    # --- Feasibility and Bounds Check ---
    if not (70.0 <= v <= 140.0) or t_drop < 0 or t_fuse < 0:
        return 0.0
    
    # --- Step 1: Calculate smoke detonation point C0 ---
    # Drone flies at a constant altitude
    uav_dir = np.array([cos(theta), sin(theta), 0.0])
    # Position of drone at the moment of release
    F_release = F0 + uav_dir * v * t_drop
    
    # Ballistic trajectory of the smoke grenade for t_fuse seconds
    # Initial velocity of grenade is the drone's velocity
    v_grenade_xy = uav_dir[:2] * v
    
    # Position change due to initial velocity and gravity
    dx = v_grenade_xy[0] * t_fuse
    dy = v_grenade_xy[1] * t_fuse
    dz = -0.5 * g * t_fuse**2
    
    C0 = F_release + np.array([dx, dy, dz]) # Detonation point
    
    t_det = t_drop + t_fuse
    
    # If detonation happens below ground, it's an invalid solution
    if C0[2] < 0:
        return 0.0

    def C_pos(t):
        """Smoke cloud center position at time t (after detonation)."""
        return C0 - np.array([0, 0, cloud_descent * (t - t_det)])

    # --- Step 2: Define the obscuration check at a specific time t ---
    def is_fully_obscured(t):
        missile_pos = M_pos(t)
        cloud_pos = C_pos(t)
        
        # Check if cloud is too close to missile (missile inside smoke)
        if np.linalg.norm(missile_pos - cloud_pos) <= R_smoke:
            return True

        sample_points = get_sample_points(missile_pos)
        
        for target_point in sample_points:
            los_vec = target_point - missile_pos # Line-of-sight vector
            dist_to_target = np.linalg.norm(los_vec)
            if dist_to_target < 1e-9:
                continue
            
            los_dir = los_vec / dist_to_target
            
            # Distance from missile to smoke intersection point
            s_hit_smoke = sphere_ray_intersection(missile_pos, los_dir, cloud_pos, R_smoke)
            
            # If the ray doesn't hit the smoke, or hits it after passing the target,
            # then this line of sight is NOT blocked. The whole target is not obscured.
            if s_hit_smoke is None or s_hit_smoke > dist_to_target:
                return False
        
        # If all 16 lines of sight were blocked, the target is fully obscured.
        return True

    # --- Step 3: Find obscuration intervals using bisection method ---
    t_start_scan = t_det
    t_end_scan = t_det + min(cloud_active, C0[2] / cloud_descent)
    
    if t_start_scan >= t_end_scan:
        return 0.0

    intervals = []
    t = t_start_scan
    is_obscured_now = is_fully_obscured(t)
    start_of_interval = t if is_obscured_now else None

    while t < t_end_scan - 1e-12:
        t_next = min(t + dt, t_end_scan)
        is_obscured_next = is_fully_obscured(t_next)

        if is_obscured_now != is_obscured_next:
            # State changed, use bisection to find the precise boundary
            a, b = t, t_next
            for _ in range(refine):
                mid = 0.5 * (a + b)
                if is_fully_obscured(mid) == is_obscured_now:
                    a = mid
                else:
                    b = mid
            boundary = 0.5 * (a + b)
            
            if is_obscured_next: # Transition from not obscured to obscured
                start_of_interval = boundary
            else: # Transition from obscured to not obscured
                if start_of_interval is not None:
                    intervals.append((start_of_interval, boundary))
                start_of_interval = None
        
        is_obscured_now = is_obscured_next
        t = t_next

    if start_of_interval is not None:
        intervals.append((start_of_interval, t_end_scan))
        
    return sum(b - a for a, b in intervals)


# ==============================================================================
# SECTION 3: DIFFERENTIAL EVOLUTION OPTIMIZER
# (Adapted from your original optimization code)
# ==============================================================================

BOUNDS = [
    (-pi, pi),      # theta
    (70.0, 140.0),            # v
    (0.0, 60.0),              # t_drop
    (0.0, sqrt(2*F0[2]/g) - 1e-6),  # t_fuse < time for grenade to hit ground
]

def _wrap_bounds(x):
    y = np.array(x, float)
    lo, hi = BOUNDS[0]
    rng = hi - lo
    y[0] = (y[0] - lo) % rng + lo
    for i, (lo, hi) in enumerate(BOUNDS[1:], start=1):
        y[i] = min(max(y[i], lo), hi)
    return y

def _rand_init():
    return np.array([
        random.uniform(*BOUNDS[0]),
        random.uniform(*BOUNDS[1]),
        random.uniform(0, 40), # Sensible practical range
        random.uniform(0.15, 16.0)
    ], float)

def differential_evolution(pop_size=60, F=0.8, CR=0.9, generations=200, seed=0):
    random.seed(seed); np.random.seed(seed)
    
    # Use a faster, less precise objective for the main search
    objective_func = lambda p: calculate_blocking_time(*p, dt=0.1, refine=10)

    pop = [_rand_init() for _ in range(pop_size)]
    scores = [objective_func(ind) for ind in pop]
    
    best_i = int(np.argmax(scores))
    best_sol, best_val = pop[best_i].copy(), scores[best_i]
    
    print(f"Gen 0 (Seed {seed}): Best score = {best_val:.4f} s")

    for g in range(generations):
        for i in range(pop_size):
            idxs = [j for j in range(pop_size) if j != i]
            a, b, c = random.sample(idxs, 3)
            
            mutant = pop[a] + F * (pop[b] - pop[c])
            
            cross_points = np.random.rand(4) < CR
            if not np.any(cross_points):
                cross_points[np.random.randint(0, 4)] = True
            
            trial = np.where(cross_points, mutant, pop[i])
            trial = _wrap_bounds(trial)
            
            f_trial = objective_func(trial)

            if f_trial >= scores[i]:
                pop[i], scores[i] = trial, f_trial
                if f_trial > best_val:
                    best_sol, best_val = trial.copy(), f_trial
        
        if (g + 1) % 50 == 0:
            print(f"Gen {g+1} (Seed {seed}): Best score = {best_val:.4f} s")
            
    return best_sol, best_val

def refine_local(sol):
    """Local random search to polish the answer using a more precise objective."""
    best = sol.copy()
    
    # Use a more precise objective for refinement
    objective_func = lambda p: calculate_blocking_time(*p, dt=0.02, refine=30)
    
    best_val = objective_func(best)
    
    for _ in range(150):
        cand = best + np.array([
            np.random.normal(0, 0.005),  # theta
            np.random.normal(0, 0.5),    # v
            np.random.normal(0, 0.08),   # t_drop
            np.random.normal(0, 0.08),   # t_fuse
        ])
        cand = _wrap_bounds(cand)
        val = objective_func(cand)
        if val > best_val:
            best, best_val = cand, val
            
    return best, best_val

# ==============================================================================
# SECTION 4: MAIN SOLVER AND REPORTING
# ==============================================================================

def solve_problem2_optimized():
    N_RESTARTS = 5
    best_overall_sol, best_overall_val = None, -1.0

    for k in range(N_RESTARTS):
        print(f"\n--- Starting Optimization Restart {k+1}/{N_RESTARTS} ---")
        sol, val = differential_evolution(seed=42 + k)
        if val > best_overall_val:
            best_overall_sol, best_overall_val = sol, val

    print("\n--- Refining best solution found ---")
    sol_ref, val_ref = refine_local(best_overall_sol)

    print("\n--- Calculating Final High-Precision Result ---")
    # Use highest precision for the final report
    final_time = calculate_blocking_time(*sol_ref, dt=0.005, refine=60)
    
    # --- Re-calculate geometry for printing ---
    theta, v, t_drop, t_fuse = sol_ref
    uav_dir = np.array([cos(theta), sin(theta), 0.0])
    F_release = F0 + uav_dir * v * t_drop
    v_grenade_xy = uav_dir[:2] * v
    C0 = F_release + np.array([v_grenade_xy[0]*t_fuse, v_grenade_xy[1]*t_fuse, -0.5*g*t_fuse**2])
    t_act = t_drop + t_fuse

    # --- Re-calculate intervals for printing ---
    # This is a bit redundant but ensures the printed intervals match the final time
    # We can skip this for brevity as the final_time is the most important output
    # For a competition, you would re-run find_intervals here.

    print("\n\n=== Optimal Plan (Ray-Tracing Model, Full Cylinder Target) ===")
    print(f"Heading theta : {theta:.9f} rad  ({theta*180/pi:.6f} deg)")
    print(f"Drone speed v : {v:.6f} m/s")
    print(f"Drop delay    : {t_drop:.9f} s")
    print(f"Fuse delay    : {t_fuse:.9f} s")
    print("-" * 60)
    print(f"Activation at : t = {t_act:.9f} s")
    print(f"Drop  point   : ({F_release[0]:.3f}, {F_release[1]:.3f}, {F_release[2]:.3f}) m")
    print(f"Active point  : ({C0[0]:.3f}, {C0[1]:.3f}, {C0[2]:.3f}) m")
    print("-" * 60)
    print(f"TOTAL BLOCKING TIME  : {final_time:.6f} s")


if __name__ == "__main__":
    solve_problem2_optimized()