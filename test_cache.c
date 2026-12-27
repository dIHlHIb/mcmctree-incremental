/* Regression tests for the opt-in Taylor cache. dIHlHIb, 2026. GPL-3.0-only.
   Include the patched implementation to exercise the actual static functions. */
#define main paml_main
#include "mcmctree.c"
#undef main

#ifdef NDEBUG
#error Run these tests with assertions enabled
#endif

/* Species tree (A,(B,(C,(D,E)))) with B missing from this locus.
   The two paths A->root and CDE->root share one unrooted edge. */
static struct TREEN gene[7], *loci[] = { gene };
static double rates[9], hess[25], grad[5], mle[5];

static void fixture(int transform)
{
   int dad[] = {5,6,7,8,8,-1,5,6,7};
   int pop[] = {0,2,3,4,5,7,8};
   int parent[] = {4,5,6,6,-1,4,5};
   int index[] = {4,0,2,3,-1,-1,1};

   mcmc.usedata = 2;
   com.clock = 3;
   com.ncode = 4;
   BFbeta = .375;
   data.ngene = 1;
   data.ns[0] = 4;
   data.root[0] = tree.root = 4;
   data.transform = transform;
   stree.nspecies = 5;
   stree.nnode = 9;
   stree.root = 5;
   tree.nnode = 7;
   nodes = gene;
   gnodes = loci;
   data.Gradient[0] = grad;
   data.Hessian[0] = hess;
   data.blMLE[0] = mle;
   for (int i = 0; i < 9; i++) {
      stree.nodes[i].father = dad[i];
      stree.nodes[i].rates = rates+i;
      rates[i] = .125+i*.01;
      stree.nodes[i].age = i<5 ? 0 : (9-i)*.3;
   }
   for (int i = 0; i < 7; i++) {
      gene[i].ipop = pop[i];
      gene[i].father = parent[i];
      gene[i].ibranch = index[i];
   }
   gene[4].sons[0] = 0;
   gene[4].sons[1] = 5;
   for (int i = 0; i < 5; i++) {
      grad[i] = i-.25;
      mle[i] = i == 0 ? 1e-7 : .06*i;
      for (int j = 0; j < 5; j++)
         hess[i*5+j] = i == j ? -30-i : (!transform && j>i ? 999 : (i+j)*.125);
   }
}

/* Independent oracle: PAML's original pruned paths and full triangle.
   Temporarily disable the reset hook so a failed commit cannot self-heal. */
static double full(void)
{
   struct TaylorCache *saved = taylor;
   taylor = NULL;
   double value = lnpD_locus(0);
   taylor = saved;
   return value;
}

static void transactions(int transform)
{
   int root[] = {0,6}, collapsed[] = {1,7,6}, inner[] = {2,8,7};
   fixture(transform);
   InitTaylor();
   assert(taylor);
   double base = lnpD_locus(0);
   assert(taylor->edge[1] == -1 && taylor->edge[0] == taylor->edge[7]);
   for (int i = 0; i < 900; i++) {
      int j = i % 9;
      int *ids = j == 5 ? root : j == 6 ? collapsed : j == 7 ? inner : &j;
      int n = j == 5 ? 2 : j == 6 || j == 7 ? 3 : 1;
      double *par = j >= 5 && j <= 7 ? &stree.nodes[j].age : rates+j;
      double old = *par;
      *par = old * (i%5 ? 1.0007 : .998);
      double d = TrialTaylor(0, n, ids);
      if (j == 1) assert(d == 0 && taylor->nchange == 0);
      if (j == 5 || j == 6) assert(taylor->nchange == 1);
      if (j == 7) assert(taylor->nchange == 3);
      assert(fabs((full()-base)-d) < 1e-10);
      if (i%4) {
         CommitTaylor(0);
         base += d;
      }
      else *par = old;
      assert(fabs(full()-base) < 1e-10);
   }
   data.lnpDi[0] = base;
   assert(fabs(lnpD_locus(0)-base) < 1e-10);
   FreeTaylor();
}

static void counterexample(void)
{
   /* Construct two representable residuals. Branch 0 carries score -2^54.
      Branch 2 moves from residual 0 to 1. Full subtraction loses the -1. */
   fixture(0);
   BFbeta = 1;
   for (int i = 0; i < 9; i++) rates[i] = 1;
   for (int i = 5; i < 9; i++) stree.nodes[i].age = 9-i;
   memset(grad, 0, sizeof(grad));
   memset(hess, 0, sizeof(hess));
   for (int i = 0; i < 5; i++) hess[6*i] = -2;
   hess[0] = -0x1p55;
   mle[0] = mle[1] = mle[2] = mle[3] = 1;
   mle[4] = 6;
   InitTaylor();
   double start = lnpD_locus(0);
   int id = 3;
   rates[id] = 2;
   double d = TrialTaylor(0, 1, &id), sub = full() - start;
   assert(sub == 0 && d == -1);
   assert(.5 < exp(sub) && .5 > exp(d));
   puts("Expected stress result: full delta 0, incremental delta -1");
   FreeTaylor();
}

int main(int argc, char **argv)
{
   fixture(0);
   assert(RequestTaylor());
   if (argc > 1) {
      /* Force one threshold at a time, through the real full evaluator.
         The larger error is invisible to the scaled check. */
      int absolute = strcmp(argv[1], "absolute") == 0;
      double fault = absolute ? 0.002 : 0.0005;
      assert(absolute || !strcmp(argv[1], "relative"));
      if (absolute) hess[0] = -100000000;
      InitTaylor();
      double score = lnpD_locus(0);
      data.lnpDi[0] = score + fault;
      double gap = fabs(data.lnpDi[0] - score);
      assert((gap > 0.001) == absolute);
      assert((gap / (1 + fabs(score)) > 1e-6) == !absolute);
      printf("Planted gap %.9g at score %.9g, scaled %.9g\n",
             gap, score, gap / (1 + fabs(score)));
      lnpD_locus(0);
      return 0; /* reaching here means the selected guard failed */
   }
   for (int i = 0; i <= 3; i++) transactions(i);
   counterexample();
   puts("Cache checks passed");
   return 0;
}
