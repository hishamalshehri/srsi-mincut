#include <bits/stdc++.h>
// #include <ext/pb_ds/assoc_container.hpp>
// #include <ext/pb_ds/tree_policy.hpp>
 
using namespace std;
// using namespace __gnu_pbds;
 
#define int long long
#define INF 1000000000
#define mod 1000000007
#define base 7001
#define base2 757
#define F first
#define S second
// #define pi acos(-1)
#define double long double
// #define ordered_set tree<int, null_type, less<int>, rb_tree_tag,tree_order_statistics_node_update>
// #define ordered_multiset tree<int, null_type, less_equal<int>, rb_tree_tag,tree_order_statistics_node_update>

// #pragma GCC optimize("O3,Ofast,unroll-loops")
// #pragma GCC target("avx2,sse3,sse4,avx")

mt19937 rng(chrono::steady_clock::now().time_since_epoch().count());

constexpr int maxn = 1000005;
const int N = 1 << (int)(ceil(log2(maxn)));

int n, m, nxt[maxn], layer[maxn], k, s, t, par[maxn];
vector<array<int, 4>> og[maxn], adj[maxn];
vector<pair<int, int>> edge;

int dfs(int v, int cur) {
    if (v == t) return cur;

    while (nxt[v] < adj[v].size()) {
        auto [u, w, rev, _] = adj[v][nxt[v]];
        nxt[v]++;
        if (!w || (layer[u] >= layer[t] && u != t) || layer[v] >= layer[u]) continue;

        int x = dfs(u, min(w, cur));
        if (x == -1) continue;

        nxt[v]--;
        adj[v][nxt[v]][1] -= min(cur, x);
        adj[u][rev][1] += min(cur, x);

        return min(cur, x);
    }
    return -1;
}

int dinic() {
    while (1) {
        for (int i = 0; i <= n + n + n + 1; i++) {
            layer[i] = -1;
            nxt[i] = 0;
        }

        queue<int> q;

        q.push(s);
        layer[s] = 0;
        while (q.size()) {
            int v = q.front(); 
            q.pop();
            for (auto [u, w, _, __] : adj[v]) {
                if (layer[u] == -1 && w > 0) {
                    layer[u] = layer[v] + 1;
                    q.push(u);
                }
            }
        }

        if (layer[t] == -1) {
            int ret = 0;
            for (auto [u, _, rev, f] : adj[s]) {
                if (!f) continue;
                ret += adj[u][rev][1];
                // cout << adj[u][rev][1] << ' ' <<  u << ' ' << rev << '\n';
            }
            return ret;
        }

        while (dfs(s, INT_MAX) > -1) {}
    }
}

signed main()
{
    cin.tie(0) -> sync_with_stdio(0);
    cin >> n >> m;

    for (int i = 1; i <= n; i++) {
        og[i + n].push_back({i, 1, og[i].size(), 1});
        og[i].push_back({i + n, 0, og[i + n].size() - 1, 0});
        par[i] = i;
    }

    for (int i = 0; i < m; i++) {
        int u, v; cin >> u >> v;
        edge.push_back({u, v});
    }

    cin >> k;

    for (int i = 0; i < k; i++) {
        int site; cin >> site;
        par[site] = n + n + 1;
    }

    for (int i = 0; i < edge.size(); i++) {
        int u = par[edge[i].F], v = par[edge[i].S];

        og[u].push_back({v + n, INF, og[v + n].size(), 1});
        og[v + n].push_back({u, 0, og[u].size() - 1, 0});

        og[v].push_back({u + n, INF, og[u + n].size(), 1});
        og[u + n].push_back({v, 0, og[v].size() - 1, 0});
    }

    t = n + n + n + 1;
    for (int i = 1; i <= n; i++) {
        if (par[i] != i) {
            cout << i << " -1\n";
            continue;
        }

        for (int j = 1; j <= n; j++) {
            adj[j] = og[j];
            adj[j + n] = og[j + n];
        }

        adj[n + n + 1] = og[n + n + 1];
        adj[n + n + n + 1] = og[n + n + n + 1];

        s = i;
        int x = dinic();

        if (x >= 1e9) cout << i << " -1\n";
        else cout << i << ' ' << x << '\n';
    }
}