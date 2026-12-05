#include <derived_store.h>
#include <stdio.h>
int main(void)
{
  derived_primordial_t p = {0};
  derived_angular_t a = {0};
  char error[512] = {0};

  if (derived_abi() != 1)
    return 1;
  if (derived_check())
    return 1;
  if (!derived_load_primordial(NULL, "invalid-name", &p, error, sizeof error) ||
      p.rows)
    return 1;
  if (!derived_load_angular(NULL, "invalid-name", &a, error, sizeof error) ||
      a.rows)
    return 1;
  derived_primordial_release(&p);
  derived_angular_release(&a);
  if (p.rows || a.rows)
    return 1;
  puts("Derived storage: 5 top-level checks passed "
       "(including 20000-row round trip and late rollback)");
  return 0;
}
