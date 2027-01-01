# https://github.com/Alice-alfha/template_set/blob/main/templete.py
# エラトステネスの篩（戻り値: 素数の昇順list）
# 10^7で 80msくらい
def eratosthenes(maxN: int):
    sieve = bytearray([0, 1]) * ((maxN+1)//2)
    sieve.extend([0] * ((maxN+1) % 2))

    sieve[1] = 0
    sieve[2] = 1

    for i in range(3, int(pow(maxN+1, 0.5))+1, 2):
        if sieve[i]:
            sieve[i*i::i*2] = bytearray(len(range(i*i, maxN+1, i*2)))

    return [x for x in range(maxN+1) if sieve[x]]


# https://github.com/Alice-alfha/template_set/blob/main/templete.py
# 線形篩 (戻り値: 最小素因数のlist)
# 10^7で 70msくらい
def linear_sieve(maxN: int):
    spf = [x for x in range(maxN+1)]
    p = []

    for i in range(2, (maxN+1)//2):
        if spf[i] == i:
            p.append(i)

        for j in p:
            if i*j > maxN:
                break
            spf[i*j] = j

            if j == spf[i]:
                break

    return spf


# https://github.com/Alice-alfha/template_set/blob/main/templete.py
# BIT
# add: bit[p]にxを加算する
# sum: l <= x < rの和
class Fenwick_Tree:
    def __init__(self, n):
        self._n = n
        self.data = [0] * n

    def add(self, p, x):
        assert 0 <= p < self._n
        p += 1
        while p <= self._n:
            self.data[p - 1] += x
            p += p & -p

    def sum(self, l, r):
        assert 0 <= l <= r <= self._n
        return self._sum(r) - self._sum(l)

    def _sum(self, r):
        s = 0
        while r > 0:
            s += self.data[r - 1]
            r -= r & -r
        return s


# https://github.com/Alice-alfha/template_set/blob/main/templete.py
# LCA求めるやつ
# lca: 2頂点のLCA
# dist 2頂点間の距離
class LCA:
    def __init__(self, n: int, edge: list):
        p = [1]
        visit = set()
        vertex_dis = [0] * (n+1)
        depth_list = []
        vertex_list = []
        vertex_dict = {x: -1 for x in range(1, n+1)}
        while p:
            u = p.pop()
            if u < 0:
                if vertex_list[-1] != -u:
                    depth_list.append(depth_list[-1] - 1)
                    vertex_list.append(-u)
                continue
            elif u in visit:
                continue

            if vertex_dict[u] == -1:
                vertex_dict[u] = len(vertex_list)

            if not depth_list:
                depth_list.append(0)
            else:
                depth_list.append(depth_list[-1] + 1)
                vertex_dis[u] = depth_list[-1]

            vertex_list.append(u)
            visit.add(u)

            for v in edge[u]:
                p.append(-u)
                p.append(v)

        self.size = 1 << (len(depth_list)-1).bit_length()
        self.n = 2 * self.size
        self.vertex = vertex_dict
        self.dis = vertex_dis

        d = [(10**18, 10**18)] * self.n
        for i in range(len(depth_list)):
            d[self.size+i] = (depth_list[i], vertex_list[i])
        for i in range(1, self.size)[::-1]:
            d[i] = min(d[i << 1], d[(i << 1) + 1])

        self.d = d

    def lca(self, tree_s, tree_g):
        d = self.d
        l = self.vertex[tree_s] + self.size
        r = self.vertex[tree_g] + self.size

        if l > r:
            l, r = r, l

        r += 1
        sml = smr = (10**18, 10**18)

        while l < r:
            if l & 1:
                sml = min(sml, d[l])
                l += 1
            if r & 1:
                r -= 1
                smr = min(d[r], smr)
            l >>= 1
            r >>= 1

        return min(sml, smr)[1]

    def dist(self, tree_s, tree_g):
        return self.dis[tree_s] + self.dis[tree_g] - self.dis[self.lca(tree_s, tree_g)] * 2


# z-alogrithm
# 部分文字列との最長共通接頭辞の長さを求める
# https://qiita.com/t_fuki/items/e682238dda6ad832ce05から引用
def z_algorithm(s):
    z = [0] * len(s)
    z[0] = len(s)

    l = r = 0
    for i in range(1, len(s)):
        if z[i-l] < r-i:
            z[i] = z[i-l]
        else:
            r = max(r, i)
            while r < len(s) and s[r] == s[r-i]:
                r += 1
            z[i] = r-i
            l = i
    return z

# Trie Tree
# 文字列検索とか挿入とか(削除はまだ)
# https://github.com/Alice-alfha/template_set/blob/main/templete.py
class Trie:
	def __init__(self):
		self.root = [{}, False]
	def insert(self, s):
		cur = self.root
		for c in s:
			cur = cur[0].setdefault(c, [{}, False])
		cur[1] = True
	def find(self, s):
		cur = self.root
		for c in s:
			if c not in cur[0]:
				return None
			cur = cur[0][c]

		return cur[1]

