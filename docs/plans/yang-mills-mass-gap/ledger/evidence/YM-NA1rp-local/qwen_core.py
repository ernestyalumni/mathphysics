import math
from typing import List, Tuple, Dict, Any, Optional

def calculate(rows: List[Tuple[float, List[Tuple[float, float, float, float, float]]]]) -> Dict[str, Any]:
    N = len(rows)
    if N < 2:
        return {"mean": None, "se": None}
    
    indices = list(range(N))
    B = min(25, N)
    
    def summarize(indices: List[int]) -> Optional[Dict[str, Any]]:
        if len(indices) < 2:
            return None
        
        lower_sum = 0.0
        upper_sum = 0.0
        gap_sum = 0.0
        old_sum = 0.0
        change1_sum = 0.0
        change2_sum = 0.0
        O_sum = 0.0
        O_sq_sum = 0.0
        
        for i in indices:
            O, cubes = rows[i]
            for w, F1, F2, G1, G2 in cubes:
                lower = w * (F1 - F2) ** 2 / 2.0
                upper = w * (O - G1) * (O - G2)
                gap = upper - lower
                old = w * ((O - F1) ** 2 + (O - F2) ** 2) / 4.0
                change1 = w * (F1 - O)
                change2 = w * (F2 - O)
                
                lower_sum += lower
                upper_sum += upper
                gap_sum += gap
                old_sum += old
                change1_sum += change1
                change2_sum += change2
                O_sum += O
                O_sq_sum += O * O
        
        mean_lower = lower_sum / len(indices)
        mean_upper = upper_sum / len(indices)
        mean_gap = gap_sum / len(indices)
        mean_old = old_sum / len(indices)
        mean_change1 = change1_sum / len(indices)
        mean_change2 = change2_sum / len(indices)
        mean_O = O_sum / len(indices)
        
        variance = math.fsum(O_sq_sum) / len(indices) - mean_O * mean_O
        if variance <= 0:
            return {
                "lower": mean_lower, "upper": mean_upper, "gap": mean_gap,
                "old": mean_old, "change1": mean_change1, "change2": mean_change2,
                "variance": variance,
                "lower_ratio": None, "upper_ratio": None,
                "gap_ratio": None, "old_ratio": None
            }
        
        return {
            "lower": mean_lower, "upper": mean_upper, "gap": mean_gap,
            "old": mean_old, "change1": mean_change1, "change2": mean_change2,
            "variance": variance,
            "lower_ratio": mean_lower / variance, "upper_ratio": mean_upper / variance,
            "gap_ratio": mean_gap / variance, "old_ratio": mean_old / variance
        }
    
    summary_dict = summarize(indices)
    
    def compute_se(summary: Dict[str, Any]) -> Optional[Dict[str, Any]]:
        if summary is None:
            return None
        
        keys = ["lower", "upper", "gap", "old", "change1", "change2"]
        values = [summary[k] for k in keys]
        
        if any(v is None for v in values):
            return None
        
        rep_mean = [v / B for v in values]
        se_values = []
        
        for i in range(B):
            block_i = int(B * i / N)
            block_indices = [j for j in indices if j != block_i]
            block_summary = summarize(block_indices)
            
            if block_summary is None:
                return None
            
            block_values = [block_summary[k] for k in keys]
            for j in range(B):
                diff = block_values[j] - rep_mean[j]
                se_values.append(diff ** 2)
        
        se_values = [math.fsum(se_values) / (B - 1)]
        se_values = [math.sqrt(se_values[0]) for _ in range(B)]
        
        return {
            "lower": se_values[0], "upper": se_values[1], "gap": se_values[2],
            "old": se_values[3], "change1": se_values[4], "change2": se_values[5]
        }
    
    error_dict = compute_se(summary_dict)
    
    return {"mean": summary_dict, "se": error_dict}
