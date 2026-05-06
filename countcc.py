import sys

class DSU:
    def __init__(self, n):
        self.parent = list(range(n))
        self.num_sets = n
        self.size = [1] * n

    def find(self, i):
        root = i
        while self.parent[root] != root:
            root = self.parent[root]
        while self.parent[i] != root:
            next_node = self.parent[i]
            self.parent[i] = root
            i = next_node
        return root

    def union(self, i, j):
        root_i = self.find(i)
        root_j = self.find(j)
        if root_i != root_j:
            # Attach smaller tree to larger tree for efficiency
            if self.size[root_i] < self.size[root_j]:
                root_i, root_j = root_j, root_i
            self.parent[root_j] = root_i
            self.size[root_i] += self.size[root_j]
            self.num_sets -= 1

def process_relations(filename):
    points = []
    
    print(f"Reading {filename}...")
    try:
        with open(filename, 'r') as f:
            for line in f:
                line = line.strip()
                if not line or line.startswith(('#', 'n:', 'skew:')):
                    continue
                try:
                    ab_part = line.split(':')[0]
                    a_str, b_str = ab_part.split(',')
                    points.append((int(a_str), int(b_str)))
                except (ValueError, IndexError):
                    continue
    except FileNotFoundError:
        print(f"Error: {filename} not found.")
        return

    n = len(points)
    if n == 0:
        print("No valid points found.")
        return

    # CRITICAL FIX: Mathematically sort ascending by 'a', then 'b'
    print("Sorting points numerically...")
    points.sort()

    dsu = DSU(n)
    print(f"Processing {n} points for connected components (threshold ±2)...")
    
    for i in range(n):
        if i > 0 and i % 10000 == 0:
            print(f"Progress: {i}/{n} points scanned...")

        j = i - 1
        curr_a, curr_b = points[i]
        
        # Now we are guaranteed curr_a >= prev_a
        while j >= 0:
            prev_a, prev_b = points[j]
            
            da = curr_a - prev_a 
            if da > 2:
                break # Safe to break because the list is strictly ascending
                
            if abs(curr_b - prev_b) <= 2:
                dsu.union(i, j)
            j -= 1

    # Calculate actual cluster sizes (ignoring isolated points size 1)
    cluster_sizes = [dsu.size[i] for i in range(n) if dsu.parent[i] == i and dsu.size[i] > 1]
    
    print("-" * 45)
    print(f"Total Unique Relations: {n}")
    print(f"Total Components (including isolated): {dsu.num_sets}")
    print(f"Number of actual clusters (>1 point): {len(cluster_sizes)}")
    
    if cluster_sizes:
        print(f"Largest cluster size: {max(cluster_sizes)} points")
    print("-" * 45)

if __name__ == "__main__":
    if len(sys.argv) < 2:
        print("Usage: python3 countcc.py allrels.uniq")
    else:
        process_relations(sys.argv[1])
