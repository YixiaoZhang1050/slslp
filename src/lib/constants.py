# =========================================================
# 1. Retail type IDs corresponding to Grasshopper panel values 1-8.
# =========================================================
ID_FLAGSHIP_ANCHOR = 1
ID_ANCHOR_LOBBY = 2
ID_PREMIUM_BEAUTY = 3
ID_FASHION_APPAREL = 4
ID_SOCIAL_DINING = 5
ID_DRINK_SNACK = 6
ID_LIFESTYLE_POP_UP = 7
ID_TRANSIT_NODE = 8

# =========================================================
# 2. Retail type names used in configuration tables and matrices.
# =========================================================
NAME_FLAGSHIP_ANCHOR = "Flagship Anchor"
NAME_ANCHOR_LOBBY = "Anchor Lobby"
NAME_PREMIUM_BEAUTY = "Premium & Beauty"
NAME_FASHION_APPAREL = "Fashion Apparel"
NAME_SOCIAL_DINING = "Social Dining"
NAME_DRINK_SNACK = "Drink & Snack"
NAME_LIFESTYLE_POP_UP = "Lifestyle & Pop-Up"
NAME_TRANSIT_NODE = "Transit Node"

# =========================================================
# 3. Mapping from type IDs to names.
# =========================================================
ATTRACTOR_TYPE_MAP = {
  ID_FLAGSHIP_ANCHOR: NAME_FLAGSHIP_ANCHOR,
  ID_ANCHOR_LOBBY: NAME_ANCHOR_LOBBY,
  ID_PREMIUM_BEAUTY: NAME_PREMIUM_BEAUTY,
  ID_FASHION_APPAREL: NAME_FASHION_APPAREL,
  ID_SOCIAL_DINING: NAME_SOCIAL_DINING,
  ID_DRINK_SNACK: NAME_DRINK_SNACK,
  ID_LIFESTYLE_POP_UP: NAME_LIFESTYLE_POP_UP,
  ID_TRANSIT_NODE: NAME_TRANSIT_NODE,
}

# Canonical names for input validation.
VALID_TENANTS_RAW = list(ATTRACTOR_TYPE_MAP.values())

# =========================================================
# 4. Numerical and geometric tolerances.
# =========================================================

# Geometric tolerance for distances, overlaps and parallelism.
TOL_GEOMETRY = 1e-5

# Small numerical threshold for division, solver bounds and vector lengths.
TOL_MATH_EPSILON = 1e-9

# Area tolerance for checking subdivision targets.
TOL_AREA = 1e-4

# Minimum number of cells per shop.
MIN_CELL_COUNT = 1


# =========================================================
# 5. Pedestrian flow simulation settings.
# =========================================================
SIMULATION_CONFIG = {
  "STEP_SIZE": 5,  # Network discretization step.
  "GRAVITY_SCALING_FACTOR": 0.01,  # Gravity-model scaling to limit the magnitude of interaction products.
  "K_SHORTEST_PATHS": 5,  # Number of alternative shortest paths per origin-destination pair.
  "LOGIT_THETA": 0.08,  # Logit sensitivity: smaller values allow more exploration; larger values favor utility.
  "PENALTY_FACTOR": 1.2,  # Edge penalty applied after each route to encourage alternative paths.
  "NOISE_LEVEL": 0.05,  # Random perturbation of perceived distance (5%).
  "SHOP_INFLUENCE_RADIUS": 20,  # Distance within which a network node can access a shop.
}

# =========================================================
# 6. Gurobi solver settings.
# =========================================================
SYNERGY_WEIGHT_DEFAULT = 2000.0  # Global weight of synergy contributions.
SOLVER_MIP_GAP = 0.01  # Relative optimality-gap tolerance (0.01 = 1%).
SOLVER_TIME_LIMIT = 400  # Maximum solve time in seconds.
SYNERGY_PRUNE_THRESHOLD = 0.3  # Synergy threshold below which auxiliary variables are omitted.


# =========================================================
# 7. Synergy matrix.
# =========================================================
SYNERGY_MATRIX = {
  # --- Row 1: Flagship Anchor (ID_1) ---
  (ID_FLAGSHIP_ANCHOR, ID_FLAGSHIP_ANCHOR): -1.0,
  (ID_FLAGSHIP_ANCHOR, ID_ANCHOR_LOBBY): -0.5,
  (ID_FLAGSHIP_ANCHOR, ID_PREMIUM_BEAUTY): 0.6,
  (ID_FLAGSHIP_ANCHOR, ID_FASHION_APPAREL): 0.5,
  (ID_FLAGSHIP_ANCHOR, ID_SOCIAL_DINING): 0.0,
  (ID_FLAGSHIP_ANCHOR, ID_DRINK_SNACK): 0.5,
  (ID_FLAGSHIP_ANCHOR, ID_LIFESTYLE_POP_UP): 0.2,
  # --- Row 2: Anchor Lobby (ID_2) ---
  (ID_ANCHOR_LOBBY, ID_ANCHOR_LOBBY): -1.0,
  (ID_ANCHOR_LOBBY, ID_PREMIUM_BEAUTY): 0.2,
  (ID_ANCHOR_LOBBY, ID_FASHION_APPAREL): -0.2,
  (ID_ANCHOR_LOBBY, ID_SOCIAL_DINING): 0.4,
  (ID_ANCHOR_LOBBY, ID_DRINK_SNACK): 0.8,
  (ID_ANCHOR_LOBBY, ID_LIFESTYLE_POP_UP): 0.6,
  # --- Row 3: Premium & Beauty (ID_3) ---
  (ID_PREMIUM_BEAUTY, ID_PREMIUM_BEAUTY): 0.7,
  (ID_PREMIUM_BEAUTY, ID_FASHION_APPAREL): 0.6,
  (ID_PREMIUM_BEAUTY, ID_SOCIAL_DINING): -0.8,
  (ID_PREMIUM_BEAUTY, ID_DRINK_SNACK): 0.0,
  (ID_PREMIUM_BEAUTY, ID_LIFESTYLE_POP_UP): 0.0,
  # --- Row 4: Fashion Apparel (ID_4) ---
  (ID_FASHION_APPAREL, ID_FASHION_APPAREL): 0.5,
  (ID_FASHION_APPAREL, ID_SOCIAL_DINING): 0.0,
  (ID_FASHION_APPAREL, ID_DRINK_SNACK): 0.0,
  (ID_FASHION_APPAREL, ID_LIFESTYLE_POP_UP): 0.2,
  # --- Row 5: Social Dining (ID_5) ---
  (ID_SOCIAL_DINING, ID_SOCIAL_DINING): 0.6,
  (ID_SOCIAL_DINING, ID_DRINK_SNACK): 0.2,
  (ID_SOCIAL_DINING, ID_LIFESTYLE_POP_UP): 0.2,
  # --- Row 6: Drink & Snack (ID_6) ---
  (ID_DRINK_SNACK, ID_DRINK_SNACK): -2.0,
  (ID_DRINK_SNACK, ID_LIFESTYLE_POP_UP): 0.2,
  # --- Row 7: Lifestyle & Pop-Up (ID_7) ---
  (ID_LIFESTYLE_POP_UP, ID_LIFESTYLE_POP_UP): 0.0,
}
